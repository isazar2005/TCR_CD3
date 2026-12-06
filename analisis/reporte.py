"""
Reporte de variantes del complejo TCR-CD3 a partir de un VCF.

Entra: un VCF en coordenadas GRCh38 (el de prueba, o el que entregue Bioinformática).
Sale:  un reporte por variante con su calidad, gen, cambio en la proteína, región,
       clasificación en ClinVar y una prioridad para revisarla.

Uso (desde la carpeta principal del proyecto):
  python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf
  python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf --vep
      --vep anota con VEP (API de Ensembl) las variantes que no están en ClinVar.
      Envía sus coordenadas a Ensembl: solo con datos simulados o públicos.
  python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf --cobertura=datos/ejemplos/paciente_prueba.regions.bed
      --cobertura agrega el reporte del mapeo (salida de mosdepth por exón; ver cobertura.py).
  --poblacion=amr agrega el riesgo familiar (población de origen, código de gnomAD).

Genera en resultados/:
  reporte_<nombre>.csv   tabla completa
  reporte_<nombre>.md    reporte legible, una ficha por variante

Necesita datos/ejemplos/variantes_conocidas.csv (python analisis/variantes_conocidas.py).

Requisito del VCF (contrato con Bioinformática): debe venir normalizado con
  bcftools norm -m -any -f GRCh38.fa entrada.vcf.gz -Oz -o normalizado.vcf.gz
Así cada indel queda escrito de una sola forma (corrido a la izquierda) y coincide
con ClinVar. Este script solo recorta las bases repetidas entre REF y ALT; correr un
indel a la izquierda dentro de un homopolímero necesita el genoma de referencia.
"""

import gzip
import sys
import urllib.error
from pathlib import Path

import pandas as pd

import bayes_acmg
import cobertura
import poblaciones
import referencia
import variantes_conocidas
import vep

VARIANTES_CONOCIDAS = Path("datos/ejemplos/variantes_conocidas.csv")
# Enfermedad de cada gen (curada por Bioinformática desde ClinGen, OMIM y MONDO)
ENFERMEDADES = Path("datos/enfermedades/enfermedades_por_gen.csv")
SALIDA = Path("resultados")

# ---------------------------------------------------------------------------
# Filtros de calidad (decisión del proyecto; documentar si se cambian)
# ---------------------------------------------------------------------------
CALIDAD_MINIMA = 20      # QUAL: confianza del llamado (escala Phred; 20 = 1% de error)
PROFUNDIDAD_MINIMA = 10  # DP: número de lecturas que cubren la posición

AVISO = ("Herramienta con fines informativos y de apoyo al análisis bioinformático. "
         "No sustituye una evaluación ni un diagnóstico clínico.")


# ---------------------------------------------------------------------------
# 1. Leer el VCF
# ---------------------------------------------------------------------------
def recortar_alelos(posicion, ref, alt):
    """
    Deja REF y ALT en su forma mínima, como bcftools norm:
      1. quita las bases finales iguales (GTT>GT -> GT>G),
      2. quita las bases iniciales iguales, dejando una base de anclaje.
    Hace falta sobre todo al separar multialélicas: REF=GT ALT=G,GTT da GT>GTT,
    que en ClinVar está escrito G>GT.
    """
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, posicion = ref[1:], alt[1:], posicion + 1
    return posicion, ref, alt


def copias_del_alelo(gt, indice_alelo):
    """
    Cuántas copias del alelo número indice_alelo (1 = primer ALT) tiene el genotipo.
    '0/1' -> 1, '1/1' -> 2, '0/2' -> 0 para el ALT 1 y 1 para el ALT 2.
    Devuelve None si no hay genotipo o tiene alelos sin leer ('./.').
    """
    if not isinstance(gt, str):
        return None
    alelos = gt.replace("|", "/").split("/")
    if "." in alelos:
        return None
    return alelos.count(str(indice_alelo))


def fase_del_alelo(gt, indice_alelo, bloque):
    """
    En qué copia del cromosoma está un alelo heterocigoto, si el genotipo viene en
    fase. Los programas de lecturas largas (Clair3, WhatsHap) escriben el genotipo con
    "|" en vez de "/" cuando saben en qué cromosoma está cada alelo: "0|1" = el ALT en
    la segunda copia, "1|0" = en la primera. El campo PS (phase set) dice a qué bloque
    pertenece: dos variantes solo se pueden comparar si están en el mismo bloque.
    Según la especificación de VCF, si no hay PS todos los genotipos en fase son del
    mismo bloque.
    Devuelve (copia, bloque): copia 1 o 2, o (None, "") si no está en fase o no es
    heterocigota.
      fase_del_alelo("0|1", 1, "118313000") → (2, "118313000")
      fase_del_alelo("0/1", 1, "")          → (None, "")
    """
    if not isinstance(gt, str) or "|" not in gt:
        return None, ""
    alelos = gt.split("|")
    if len(alelos) != 2 or alelos.count(str(indice_alelo)) != 1:
        return None, ""
    return alelos.index(str(indice_alelo)) + 1, (bloque if bloque not in (None, "", ".") else "sin_PS")


def leer_vcf(ruta):
    """
    Lee un VCF (puede estar comprimido .gz) y devuelve una fila por variante.
    Si una línea tiene varios alelos alternativos (ALT = "A,T"), se separan y
    cada uno se recorta a su forma mínima.
    Si hay una muestra, saca su genotipo (GT), su profundidad (DP) y cuántas
    copias tiene de cada alelo alternativo.
    """
    abrir = gzip.open if str(ruta).endswith(".gz") else open
    filas = []
    with abrir(ruta, "rt") as f:
        for linea in f:
            if linea.startswith("#"):
                continue  # encabezado
            campos = linea.rstrip("\n").split("\t")
            chrom, pos, ident, ref, alts, qual, filtro, info = campos[:8]

            # INFO: "DP=35;GENE=CD3E" -> {"DP": "35", "GENE": "CD3E"}
            info_dict = dict(p.split("=", 1) if "=" in p else (p, True)
                             for p in info.split(";") if p and p != ".")

            # Muestra: FORMAT "GT:DP" y valores "0/1:35"
            muestra = {}
            if len(campos) >= 10:
                muestra = dict(zip(campos[8].split(":"), campos[9].split(":")))

            profundidad = muestra.get("DP", info_dict.get("DP"))
            genotipo = muestra.get("GT")
            for indice, alt in enumerate(alts.split(","), start=1):
                posicion, ref_min, alt_min = recortar_alelos(int(pos), ref, alt)
                copia, bloque = fase_del_alelo(genotipo, indice, muestra.get("PS"))
                filas.append({
                    "cromosoma": chrom.removeprefix("chr"),
                    "posicion": posicion,
                    "id": ident,
                    "ref": ref_min,
                    "alt": alt_min,
                    "calidad": None if qual == "." else float(qual),
                    "filtro_vcf": filtro,
                    "profundidad": None if profundidad in (None, ".") else int(profundidad),
                    "genotipo": genotipo,
                    "copias_alt": copias_del_alelo(genotipo, indice),
                    "copia": copia,               # 1 o 2 si está en fase (lecturas largas)
                    "bloque_fase": bloque,
                })
    return pd.DataFrame(filas)


# ---------------------------------------------------------------------------
# 2. Control de calidad
# ---------------------------------------------------------------------------
def revisar_calidad(fila):
    """Devuelve 'PASA' o el motivo por el que la variante no es confiable."""
    motivos = []
    faltan = [nombre for nombre, valor in (("QUAL", fila["calidad"]), ("DP", fila["profundidad"]))
              if pd.isna(valor)]
    if faltan:
        motivos.append(f"sin datos de calidad (falta {' y '.join(faltan)})")
    if fila["filtro_vcf"] not in ("PASS", "."):
        motivos.append(f"filtro del VCF: {fila['filtro_vcf']}")
    if pd.notna(fila["calidad"]) and fila["calidad"] < CALIDAD_MINIMA:
        motivos.append(f"QUAL {fila['calidad']:.0f} < {CALIDAD_MINIMA}")
    if pd.notna(fila["profundidad"]) and fila["profundidad"] < PROFUNDIDAD_MINIMA:
        motivos.append(f"DP {fila['profundidad']:.0f} < {PROFUNDIDAD_MINIMA}")
    return "PASA" if not motivos else "; ".join(motivos)


def cigosidad(fila):
    """
    Según las copias de ESTE alelo alternativo (no del genotipo completo):
    1 copia -> heterocigota, 2 -> homocigota. En '1/2' cada ALT es heterocigota
    (el paciente tiene los dos alelos alternativos, uno en cada cromosoma).
    """
    copias = fila["copias_alt"]
    if pd.isna(copias):
        return "desconocida"
    ploidia = len(fila["genotipo"].replace("|", "/").split("/"))
    if ploidia == 1:
        return "hemicigota" if copias == 1 else "referencia"
    return {0: "referencia", 1: "heterocigota"}.get(int(copias), "homocigota")


# ---------------------------------------------------------------------------
# 3. Cruzar con las variantes conocidas
# ---------------------------------------------------------------------------
def rangos_de_genes(conocidas):
    """
    Rango aproximado de cada gen, a partir de las variantes de ClinVar.
    Provisional: se reemplaza por el BED con las coordenadas de los genes
    cuando lo entregue Bioinformática.
    """
    c = conocidas.dropna(subset=["PositionVCF"])
    return (c.groupby("gen")
             .agg(cromosoma=("Chromosome", "first"),
                  inicio=("PositionVCF", "min"), fin=("PositionVCF", "max"))
             .reset_index())


def gen_por_posicion(fila, rangos):
    dentro = rangos[(rangos["cromosoma"].astype(str) == fila["cromosoma"])
                    & (rangos["inicio"] <= fila["posicion"]) & (rangos["fin"] >= fila["posicion"])]
    return dentro["gen"].iloc[0] if not dentro.empty else None


def anotar(vcf, conocidas):
    """Une cada variante del VCF con su anotación (misma posición, REF y ALT)."""
    conocidas = conocidas.copy()
    conocidas["cromosoma"] = conocidas["Chromosome"].astype(str)
    conocidas["posicion"] = conocidas["PositionVCF"].astype("Int64")
    columnas = ["cromosoma", "posicion", "ReferenceAlleleVCF", "AlternateAlleleVCF",
                "gen", "VariationID", "hgvs_c", "hgvs_p", "posicion_proteina",
                "consecuencia", "grupo", "ClinicalSignificance", "ReviewStatus",
                "regiones", "tirosina_ITAM", "nucleo_ITAM", "PhenotypeList",
                "aa_alt", "blosum62", "grantham", "tipo_cambio", "prob_rf",
                "aa_ortologos", "cons_iguales", "cons_similares", "cons_comparables", "conservada",
                "nota_alineamiento", "nmd", "nota_nmd"]
    tabla = vcf.merge(conocidas[columnas],
                      left_on=["cromosoma", "posicion", "ref", "alt"],
                      right_on=["cromosoma", "posicion", "ReferenceAlleleVCF", "AlternateAlleleVCF"],
                      how="left").drop(columns=["ReferenceAlleleVCF", "AlternateAlleleVCF"])
    tabla["en_clinvar"] = tabla["VariationID"].notna()

    # Las que no están en ClinVar: al menos decir en qué gen caen
    rangos = rangos_de_genes(conocidas)
    sin_gen = tabla["gen"].isna()
    tabla.loc[sin_gen, "gen"] = tabla[sin_gen].apply(gen_por_posicion, axis=1, rangos=rangos)
    # Dónde cae respecto a los exones MANE (sirve también sin ClinVar ni VEP)
    tabla = variantes_conocidas.agregar_ubicacion(tabla, "cromosoma", "posicion", "ref", "alt", gen="gen")
    tabla["tirosina_ITAM"] = tabla["tirosina_ITAM"].fillna(False).astype(bool)
    tabla["nucleo_ITAM"] = tabla["nucleo_ITAM"].fillna("")
    tabla["conservada"] = tabla["conservada"].fillna("")
    tabla["nota_alineamiento"] = tabla["nota_alineamiento"].fillna("")
    tabla["tipo_cambio"] = tabla["tipo_cambio"].fillna("")
    tabla["nmd"] = tabla["nmd"].fillna("")
    tabla["nota_nmd"] = tabla["nota_nmd"].fillna("")
    tabla["anotada_con"] = tabla["en_clinvar"].map({True: "ClinVar", False: ""})
    for columna in COLUMNAS_VEP:
        tabla[columna] = None
    # REF de GRCh38 en esa posición, con la secuencia guardada en el repositorio
    # (referencia.py): se comprueba sin enviar nada. "" si cae fuera de las regiones
    tabla["ref_genoma"] = [referencia.ref_del_genoma(c, p, r) for c, p, r
                           in zip(tabla["cromosoma"], tabla["posicion"], tabla["ref"])]
    # Frecuencia en gnomAD de cada variante del paciente (para PM2 y BA1)
    return poblaciones.agregar_frecuencias(tabla)


# ---------------------------------------------------------------------------
# 3b. Anotar con VEP las que no están en ClinVar (opcional: --vep)
# ---------------------------------------------------------------------------
COLUMNAS_VEP = ["transcrito_vep", "consecuencia_vep", "sift", "polyphen", "frecuencia_gnomad", "rsid"]
COLUMNAS_PROTEINA = ["hgvs_c", "hgvs_p", "posicion_proteina", "consecuencia", "splicing_mane",
                     "posicion_splicing", "regiones",
                     "tirosina_ITAM", "nucleo_ITAM", "aa_alt", "blosum62", "grantham",
                     "tipo_cambio", "prob_rf", "aa_ortologos", "cons_iguales", "cons_similares",
                     "cons_comparables", "conservada", "nota_alineamiento", "nmd", "nota_nmd"]


def anotar_con_vep(tabla):
    """
    Para las variantes de los 4 genes que no están en ClinVar:
      1. comprueba que la REF del VCF sea la de GRCh38 (columna ref_genoma; ya viene de
         la secuencia guardada, y solo se le pregunta a Ensembl si cae fuera de ella);
      2. pide a VEP el cambio en el transcrito de ClinVar, SIFT, PolyPhen y gnomAD;
      3. pasa ese cambio por las mismas reglas que las variantes de ClinVar
         (variantes_conocidas.anotar_proteina: región, ITAM, conservación, splicing).
    """
    pendientes = tabla[~tabla["en_clinvar"] & tabla["gen"].notna()]
    if pendientes.empty:
        return tabla
    claves = ["cromosoma", "posicion", "ref", "alt"]
    variantes = pendientes[claves].drop_duplicates()

    sin_ref_local = pendientes.loc[pendientes["ref_genoma"] == "", claves].drop_duplicates()
    referencia_remota = vep.consultar_referencia(sin_ref_local) if not sin_ref_local.empty else {}
    anotadas = vep.leer_respuesta_vep(vep.consultar_vep(variantes))
    anotadas["GeneSymbol"] = anotadas["gen_vep"]
    anotadas = variantes_conocidas.anotar_proteina(anotadas)

    anotadas = anotadas.set_index(claves)
    for indice, fila in pendientes.iterrows():
        clave = tuple(fila[claves])
        ref_genoma = fila["ref_genoma"] or referencia_remota.get(
            (fila["cromosoma"], fila["posicion"], fila["ref"]), "")
        tabla.at[indice, "ref_genoma"] = ref_genoma
        if ref_genoma and ref_genoma != fila["ref"]:
            continue   # VEP la anotaría con la base del genoma: sería otro alelo
        if clave not in anotadas.index or pd.isna(anotadas.at[clave, "hgvs_c"]):
            continue
        for columna in COLUMNAS_PROTEINA + COLUMNAS_VEP:
            tabla.at[indice, columna] = anotadas.at[clave, columna]
        tabla.at[indice, "anotada_con"] = "VEP"
    tabla["nucleo_ITAM"] = tabla["nucleo_ITAM"].fillna("")
    tabla["conservada"] = tabla["conservada"].fillna("")
    tabla["nota_alineamiento"] = tabla["nota_alineamiento"].fillna("")
    tabla["tipo_cambio"] = tabla["tipo_cambio"].fillna("")
    return tabla


# ---------------------------------------------------------------------------
# 4. Prioridad (reglas simples; base para el puntaje bayesiano más adelante)
# ---------------------------------------------------------------------------
TRUNCANTES = {"nonsense", "frameshift", "splicing", "perdida_inicio"}
SIN_CAMBIO_PROTEINA = {"sinonima", "intronica", "UTR_5", "UTR_3"}
FUERA_DEL_TRANSCRITO = {"upstream", "downstream"}   # antes del exón 1 o después del último
# Ubicaciones donde una variante que cambia la proteína puede, además, alterar el splicing
CERCA_DEL_SPLICING = {"region_splicing", "borde_exon"}


def ubicacion_splicing(fila):
    """(categoría, detalle) de ubicar_en_transcrito; vacíos si no hay dato (o es NaN)."""
    categoria, detalle = fila.get("splicing_mane", ""), fila.get("posicion_splicing", "")
    return ("" if pd.isna(categoria) else categoria), ("" if pd.isna(detalle) else detalle)
REGIONES_CLAVE = {"ITAM", "transmembrana", "Ig-like", "peptido_senal"}
# Regiones donde una missense en una posición conservada sube a Alta (decidido el
# 5 de diciembre). La conservación solo SUBE la prioridad, nunca la baja: las 3
# missense patogénicas de ClinVar (CD247 p.Gln70) están en una posición variable.
REGIONES_CONSERVADAS_ALTA = {"ITAM", "transmembrana", "Ig-like"}
# ACMG BA1 (Richards et al. 2015): una variante con frecuencia > 5 % en la población
# es benigna por sí sola; ninguna enfermedad rara como la SCID puede ser tan común.
FRECUENCIA_BENIGNA = 0.05


def texto_conservacion(fila):
    """'idéntico en 6/6 especies' o '' si no hay datos."""
    if pd.isna(fila.get("cons_comparables")) or fila.get("conservada", "") == "":
        return ""
    return f"idéntico en {int(fila['cons_iguales'])}/{int(fila['cons_comparables'])} especies"


def prioridad(fila):
    """Devuelve (prioridad, motivo). Alta / Media / Baja / No evaluable / Fuera de los genes."""
    nivel, motivo = prioridad_por_reglas(fila)
    # Una variante que cambia la proteína pero cae junto a un borde de splicing:
    # se avisa en el motivo, sin cambiar la prioridad (ej. CD247 p.Gln101Ter, primera
    # base del exón 5). Solo es una nota: en esas bases ClinVar tiene casi solo benignas
    ubicacion, donde = ubicacion_splicing(fila)
    if (nivel in ("Alta", "Media", "Baja") and ubicacion in CERCA_DEL_SPLICING
            and fila.get("consecuencia") != "region_splicing"):
        motivo += f" · junto a un borde de splicing ({donde}): puede afectar el splicing (revisar)"
    if fila.get("anotada_con") == "VEP" and nivel in ("Alta", "Media", "Baja"):
        motivo += " · anotada con VEP (no está en ClinVar)"
    return nivel, motivo


CLASES_CLINVAR = {"Pathogenic": "patogénica", "Likely pathogenic": "probablemente patogénica",
                  "Pathogenic/Likely pathogenic": "patogénica / probablemente patogénica",
                  "Benign": "benigna", "Likely benign": "probablemente benigna",
                  "Benign/Likely benign": "benigna / probablemente benigna"}


def clase_clinvar(fila):
    """'probablemente patogénica' para 'Likely pathogenic' (la clase exacta de ClinVar)."""
    clase = str(fila.get("ClinicalSignificance", ""))
    return CLASES_CLINVAR.get(clase, clase)


def ref_no_coincide(fila):
    """True si la REF del VCF no es la base de GRCh38 en esa posición (VCF en otro genoma)."""
    ref_genoma = fila.get("ref_genoma") or ""
    return bool(ref_genoma) and ref_genoma != fila["ref"]


def titulo_gen(fila):
    """El gen, o 'Fuera del panel' si la variante no cae en ninguno de los 4 genes."""
    return texto(fila["gen"], "Fuera del panel")


def prioridad_por_reglas(fila):
    if fila["calidad_ok"] != "PASA":
        return "No evaluable", f"No pasa el control de calidad ({fila['calidad_ok']})"
    if pd.isna(fila["gen"]):
        return "Fuera de los genes", "No cae en CD3D, CD3E, CD3G ni CD247"
    if ref_no_coincide(fila):
        return "No evaluable", (f"La REF del VCF ({fila['ref']}) no es la de GRCh38 "
                                f"({fila['ref_genoma']}): ¿VCF en GRCh37 o mal formado? "
                                "No se anota (ni con VEP): las coordenadas no son confiables")
    if not fila["en_clinvar"] and fila.get("anotada_con") != "VEP":
        return prioridad_por_ubicacion(fila)

    grupo, consecuencia = fila["grupo"], fila["consecuencia"]
    # En regiones.csv la transmembrana tiene la descripción "helice"
    regiones = {"transmembrana" if r == "helice" else r for r in str(fila["regiones"]).split(";")}

    if grupo == "Patogenica":
        return "Alta", f"Clasificada en ClinVar como {clase_clinvar(fila)}"
    frecuencia = fila.get("frecuencia_gnomad")
    if frecuencia is not None and pd.notna(frecuencia) and frecuencia > FRECUENCIA_BENIGNA:
        return "Baja", f"Frecuente en la población (gnomAD {frecuencia:.1%} > 5 %, criterio BA1)"
    if fila["nucleo_ITAM"]:
        que = "la tirosina" if fila["nucleo_ITAM"].startswith("Y") else "la L/I (Y+3)"
        return "Alta", f"Cambia {que} de un YxxL/I del ITAM ({fila['nucleo_ITAM']})"
    if grupo == "Benigna":
        return "Baja", f"Clasificada en ClinVar como {clase_clinvar(fila)}"
    _ubicacion, donde = ubicacion_splicing(fila)
    if consecuencia == "splicing" and donde:
        return "Alta", (f"Sitio canónico de splicing ({donde}): "
                        "probablemente destruye la proteína")
    if consecuencia in TRUNCANTES:
        return "Alta", f"Variante {consecuencia}: probablemente destruye la proteína"
    conservada = fila.get("conservada", "") == "si"
    if consecuencia == "missense" and conservada and regiones & REGIONES_CONSERVADAS_ALTA:
        cuales = ", ".join(sorted(regiones & REGIONES_CONSERVADAS_ALTA))
        return "Alta", (f"missense en una región clave ({cuales}) y en una posición conservada "
                        f"({texto_conservacion(fila)})")
    if consecuencia == "missense" and conservada:
        return "Media", f"missense en una posición conservada ({texto_conservacion(fila)})"
    if consecuencia in ("missense", "inframe_indel") and regiones & REGIONES_CLAVE:
        return "Media", f"{consecuencia} en una región clave ({', '.join(sorted(regiones & REGIONES_CLAVE))})"
    if consecuencia in ("missense", "inframe_indel"):
        return "Media", f"{consecuencia} de significado incierto"
    if consecuencia == "perdida_stop":
        return "Media", "Pérdida del codón de parada: la proteína se alarga"
    if consecuencia == "region_splicing":
        return "Media", (f"Región de splicing ({donde or 'donador +3 a +6 o aceptor -3'}): "
                         "puede afectar el splicing (revisar)")
    if consecuencia in FUERA_DEL_TRANSCRITO:
        return "Baja", (f"Fuera del transcrito MANE ({donde}): "
                        "no cambia la proteína")
    if consecuencia in SIN_CAMBIO_PROTEINA:
        return "Baja", f"{consecuencia}: no cambia la proteína"
    # solo_genomica u otra: no sabemos qué le pasa a la proteína
    return "Media", f"{consecuencia}: efecto en la proteína sin determinar (revisar a mano)"


def prioridad_por_ubicacion(fila):
    """
    Variante que no está en ClinVar y que no se anotó con VEP: no se sabe qué le hace
    a la proteína, pero sí dónde cae respecto a los exones (ubicar_en_transcrito).
    """
    ubicacion, donde = ubicacion_splicing(fila)
    if ubicacion == "sitio_canonico":
        return "Alta", f"Sitio canónico de splicing ({donde}), aunque no está en ClinVar"
    if ubicacion == "region_splicing":
        return "Media", f"Región de splicing ({donde}): puede afectar el splicing (revisar); no está en ClinVar"
    if ubicacion == "intronica":
        return "Baja", f"Intrónica, lejos del borde ({donde}); no está en ClinVar"
    if ubicacion in FUERA_DEL_TRANSCRITO:
        return "Baja", f"Fuera del transcrito MANE ({donde}); no está en ClinVar"
    return "Media", "No está en ClinVar: falta anotarla (correr con --vep)"


ORDEN_PRIORIDAD = ["Alta", "Media", "Baja", "No evaluable", "Fuera de los genes"]


# ---------------------------------------------------------------------------
# 5. Enfermedad del gen y herencia
# ---------------------------------------------------------------------------
def leer_enfermedades(ruta=ENFERMEDADES):
    """{gen: fila de la tabla} (Gen;Enfermedad_asociada;OMIM;MONDO;Herencia;Validez_ClinGen;...)."""
    if not Path(ruta).exists():
        return {}
    # La tabla viene de Excel: separada por ";" y con BOM (por eso "utf-8-sig")
    tabla = pd.read_csv(ruta, sep=";", encoding="utf-8-sig", dtype=str)
    return {fila["Gen"]: fila for _, fila in tabla.iterrows()}


def lista_variantes(grupo):
    """'p.Leu152Pro (heterocigota), c.520+2T>C (heterocigota)'."""
    return ", ".join(f"{texto(v['hgvs_p'], texto(v['hgvs_c'], f'chr{v.cromosoma}:{v.posicion}'))} "
                     f"({v['cigosidad']})" for _, v in grupo.iterrows())


def relacion_de_fase(a, b):
    """
    "trans" (cada variante en una copia distinta del cromosoma), "cis" (las dos en la
    misma copia) o "" si no se sabe (sin fase, o en bloques de fase distintos).
    """
    copia_a, copia_b = a.get("copia"), b.get("copia")
    if pd.isna(copia_a) or pd.isna(copia_b) or not a.get("bloque_fase"):
        return ""
    if a.get("bloque_fase") != b.get("bloque_fase"):
        return ""
    return "cis" if copia_a == copia_b else "trans"


def interpretar_gen(grupo, enfermedad):
    """
    Qué significan juntas las variantes de un gen, según la herencia de su enfermedad.
    Devuelve (estado, explicación). Solo cuentan las variantes que pasan la calidad.

    Las 4 enfermedades del complejo CD3 son autosómicas RECESIVAS: hacen falta las dos
    copias del gen alteradas. Con una sola, la persona es portadora (no se espera la
    enfermedad). Las dos copias pueden tener la misma variante (homocigota) o dos
    variantes distintas, una en cada cromosoma (heterocigota compuesta).
    """
    altas = grupo[grupo["prioridad"] == "Alta"]
    medias = grupo[grupo["prioridad"] == "Media"]
    nombre = enfermedad["Enfermedad_asociada"]
    if altas.empty:
        return "sin_alta", "Ninguna variante de prioridad Alta en este gen."
    if "recesiva" not in str(enfermedad["Herencia"]).lower():
        return "otra_herencia", f"Herencia {enfermedad['Herencia']}: interpretar a mano."
    if (altas["cigosidad"] == "homocigota").any():
        return "compatible", (f"Las dos copias del gen tienen una variante de prioridad Alta "
                              f"({lista_variantes(altas[altas['cigosidad'] == 'homocigota'])}): "
                              f"con herencia recesiva, es compatible con {nombre}.")
    if (altas["cigosidad"] == "desconocida").any():
        return "desconocida", ("No se conoce la cigosidad: no se puede decir si es portador "
                               "o si es compatible con la enfermedad.")
    if len(altas) >= 2:
        # Con la fase de las lecturas largas se sabe si están en copias distintas
        pares = [(a, b) for i, (_, a) in enumerate(altas.iterrows())
                 for _, b in list(altas.iterrows())[i + 1:]]
        relaciones = [relacion_de_fase(a, b) for a, b in pares]
        if "trans" in relaciones:
            a, b = pares[relaciones.index("trans")]
            return "compatible", (
                f"Dos variantes de prioridad Alta en copias distintas del gen "
                f"({lista_variantes(pd.DataFrame([a, b]))}; en fase, mismo bloque de lecturas "
                f"largas): heterocigoto compuesto, compatible con {nombre}.")
        if relaciones and all(r == "cis" for r in relaciones):
            return "portador", (
                f"Las variantes de prioridad Alta ({lista_variantes(altas)}) están en la MISMA "
                f"copia del gen (en fase, mismo bloque de lecturas largas): la otra copia está "
                f"sana, así que el paciente sería portador y no se espera {nombre}.")
        sin_resolver = (" Están en fase pero en bloques distintos: las lecturas no las unen."
                        if altas["copia"].notna().all() else "") if "copia" in altas else ""
        return "posible_compuesto", (
            f"Dos o más variantes de prioridad Alta en el mismo gen ({lista_variantes(altas)}). "
            f"Si están en cromosomas distintos (heterocigoto compuesto) es compatible con {nombre}; "
            "si están en el mismo cromosoma, el paciente es portador. Hay que confirmar la fase: "
            "con lecturas largas de Nanopore que cubran las dos posiciones, o estudiando a los padres."
            + sin_resolver)
    if not medias.empty:
        alta = altas.iloc[0]
        relaciones = [relacion_de_fase(alta, media) for _, media in medias.iterrows()]
        if all(r == "cis" for r in relaciones):
            return "portador", (
                f"Una sola variante de prioridad Alta ({lista_variantes(altas)}): con herencia "
                f"recesiva el paciente sería portador. La de prioridad Media ({lista_variantes(medias)}) "
                "está en la MISMA copia del gen (en fase): aunque resultara dañina, la otra copia "
                "sigue sana.")
        en_trans = medias[[r == "trans" for r in relaciones]]
        if not en_trans.empty:
            return "portador_revisar", (
                f"Una sola variante de prioridad Alta ({lista_variantes(altas)}): con herencia "
                f"recesiva el paciente sería portador. Pero la de prioridad Media "
                f"({lista_variantes(en_trans)}) está en la OTRA copia del gen (en fase): si "
                f"resultara dañina, sería compatible con {nombre}.")
        return "portador_revisar", (
            f"Una sola variante de prioridad Alta ({lista_variantes(altas)}): con herencia recesiva "
            f"el paciente sería portador. Pero hay otra de prioridad Media en el mismo gen "
            f"({lista_variantes(medias)}): si resultara dañina y estuviera en el otro cromosoma, "
            f"sería compatible con {nombre}.")
    return "portador", (
        f"Una sola copia alterada ({lista_variantes(altas)}): con herencia recesiva el paciente "
        f"sería portador y no se espera {nombre}, salvo que haya una segunda variante no "
        "detectada en el gen (por ejemplo, una deleción grande o una zona sin cobertura).")


ESTADOS_GEN = {
    "compatible": "Compatible con la enfermedad",
    "posible_compuesto": "Posible heterocigoto compuesto (confirmar fase)",
    "portador_revisar": "Portador (revisar la variante de prioridad Media)",
    "portador": "Portador",
    "desconocida": "Cigosidad desconocida",
    "otra_herencia": "Interpretar a mano",
    "sin_alta": "Sin variantes de prioridad Alta",
}


def agregar_enfermedades(tabla, enfermedades):
    """Columnas enfermedad, OMIM, herencia y nota_herencia (esta última solo en las de prioridad Alta)."""
    for columna in ("enfermedad", "OMIM", "herencia", "validez_ClinGen", "nota_herencia"):
        tabla[columna] = ""
    evaluables = tabla[(tabla["calidad_ok"] == "PASA") & tabla["gen"].notna()]
    for gen, grupo in evaluables.groupby("gen"):
        enfermedad = enfermedades.get(gen)
        if enfermedad is None:
            continue
        del_gen = tabla["gen"] == gen
        tabla.loc[del_gen, "enfermedad"] = enfermedad["Enfermedad_asociada"]
        tabla.loc[del_gen, "OMIM"] = enfermedad["OMIM"]
        tabla.loc[del_gen, "herencia"] = enfermedad["Herencia"]
        tabla.loc[del_gen, "validez_ClinGen"] = enfermedad["Validez_ClinGen"]
        _estado, explicacion = interpretar_gen(grupo, enfermedad)
        tabla.loc[grupo.index[grupo["prioridad"] == "Alta"], "nota_herencia"] = explicacion
    return tabla


def resumen_por_gen(tabla, enfermedades, poblacion=None):
    """
    Una fila por gen con variantes: enfermedad, herencia, cuántas Alta e interpretación.
    Si se da la población de origen del paciente (código de gnomAD, p. ej. "amr"),
    agrega el riesgo para los hijos si la pareja es de esa misma población.
    """
    riesgo = poblaciones.leer_riesgo() if poblacion else None
    filas = []
    evaluables = tabla[(tabla["calidad_ok"] == "PASA") & tabla["gen"].notna()]
    for gen, grupo in evaluables.groupby("gen"):
        enfermedad = enfermedades.get(gen)
        if enfermedad is None:
            continue
        estado, explicacion = interpretar_gen(grupo, enfermedad)
        fila = {"gen": gen, "enfermedad": enfermedad["Enfermedad_asociada"],
                "OMIM": enfermedad["OMIM"], "herencia": enfermedad["Herencia"],
                "variantes_alta": int((grupo["prioridad"] == "Alta").sum()),
                "interpretacion": ESTADOS_GEN[estado], "explicacion": explicacion}
        if riesgo is not None:
            de_la_poblacion = riesgo[(riesgo["gen"] == gen) & (riesgo["poblacion"] == poblacion)]
            fila["riesgo_familiar"] = "" if de_la_poblacion.empty else poblaciones.riesgo_familiar(
                estado, float(de_la_poblacion["q"].iloc[0]),
                de_la_poblacion["q_es_limite_superior"].iloc[0] in (True, "True"))
        filas.append(fila)
    return pd.DataFrame(filas)


# ---------------------------------------------------------------------------
# 6. Escribir el reporte
# ---------------------------------------------------------------------------
def texto(valor, si_falta="—"):
    if pd.isna(valor) or valor == "":
        return si_falta
    if isinstance(valor, float) and valor.is_integer():
        return str(int(valor))
    return str(valor).replace("helice", "transmembrana")


NOMBRES_CONSERVADA = {"si": "conservada", "no": "no conservada",
                      "pocas_especies": "pocas especies comparables"}


def nombre_conservacion(v):
    """
    Texto de la conservación. "Casi conservada" cuando solo cambia en 1 de ≥ 5 especies
    (ej. CD3D p.Thr115: T en 5/6, I en Xenopus). Es solo para leer el reporte: para la
    prioridad sigue contando como no conservada (la regla exige todas las especies).
    """
    comparables, iguales = v.get("cons_comparables"), v.get("cons_iguales")
    if (v["conservada"] == "no" and pd.notna(comparables) and comparables >= 5
            and iguales == comparables - 1):
        return "casi conservada (cambia en 1 especie; para la prioridad cuenta como no conservada)"
    return NOMBRES_CONSERVADA.get(v["conservada"], v["conservada"])


def linea_conservacion(v):
    """Ej.: 'Mm:L Rn:L Bt:L Gg:L Xt:I Tr:V · idéntico en 4/6 especies → no conservada
    · parecido (BLOSUM62 > 0) en 6/6'."""
    linea = f"{v['aa_ortologos']} · {texto_conservacion(v)} → {nombre_conservacion(v)}"
    if pd.notna(v.get("cons_similares")) and v["cons_similares"] != v["cons_iguales"]:
        linea += f" · parecido (BLOSUM62 > 0) en {int(v['cons_similares'])}/{int(v['cons_comparables'])}"
    if v["nota_alineamiento"]:
        linea += f" (ojo: {v['nota_alineamiento']})"
    return linea


def linea_gnomad(v):
    """Ej.: 'no está en gnomAD' o '0.0004 % (máx. 0.002 % en Latina / americana mezclada)'."""
    en_gnomad = v.get("en_gnomad")
    if en_gnomad is None or pd.isna(en_gnomad):
        return ""
    if not en_gnomad:
        return "no está en gnomAD v4"
    linea = f"{v['af_gnomad']:.4%}"
    if v.get("poblacion_max"):
        linea += (f" (máx. {v['af_max_poblacion']:.4%} en "
                  f"{poblaciones.POBLACIONES.get(v['poblacion_max'], v['poblacion_max'])})")
    return linea


def linea_fase(v):
    """'copia 2 del cromosoma (bloque de fase 118313000)' o '' si no está en fase."""
    if pd.isna(v.get("copia")):
        return ""
    bloque = v.get("bloque_fase")
    bloque = "sin PS: un solo bloque" if bloque == "sin_PS" else f"bloque de fase {bloque}"
    return f"copia {int(v['copia'])} del cromosoma ({bloque})"


def linea_acmg(v):
    """
    Ej.: 'PM1 (×4.33) · PP3_fuerte (×18.7) → 0.900, probablemente patogénica'.
    Si el stop prematuro escapa del NMD, se explica por qué PVS1 no es completo.
    """
    if not v.get("clase_acmg"):
        return ""
    linea = f"{v['evidencia_acmg']} → {v['prob_posterior']:.3f}, {v['clase_acmg']}"
    if v.get("nmd") == "escapa":
        linea += f" · PVS1 no es completo: {v['nota_nmd']}, escapa del NMD (se fabrica una proteína corta)"
    return linea


def linea_cambio(v):
    """Ej.: 'Leu → Pro · BLOSUM62 −3 · Grantham 98 (moderadamente conservador) · Random Forest 0.82'.
    Solo missense. El Random Forest usa el cambio y la región de UniProt (modelo_patogenicidad.py)."""
    if not v.get("tipo_cambio"):
        return ""
    linea = (f"{v['hgvs_p'][2:5]} → {v['aa_alt']} · BLOSUM62 {int(v['blosum62'])} · "
             f"Grantham {int(v['grantham'])} ({v['tipo_cambio']})")
    if pd.notna(v.get("prob_rf")):
        linea += f" · Random Forest {v['prob_rf']:.2f}"
    return linea


def linea_vep(v):
    """Ej.: 'missense_variant · SIFT deleterious · PolyPhen probably_damaging · gnomAD 0.002 % · rs123'."""
    partes = [texto(v["consecuencia_vep"])]
    if v["sift"]:
        partes.append(f"SIFT {v['sift']}")
    if v["polyphen"]:
        partes.append(f"PolyPhen {v['polyphen']}")
    frecuencia = v["frecuencia_gnomad"]
    partes.append(f"gnomAD {frecuencia:.4%}" if frecuencia is not None and pd.notna(frecuencia)
                  else "no está en gnomAD")
    if v["rsid"]:
        partes.append(str(v["rsid"]))
    return " · ".join(partes)


def lineas_cobertura(tabla):
    """Sección "Reporte del mapeo" del Markdown."""
    genes = tabla.attrs.get("cobertura_genes")
    lineas = ["## Reporte del mapeo (cobertura por exón)", ""]
    if genes is None or genes.empty:
        return lineas + ["No se entregó la cobertura (salida de mosdepth): no se puede saber qué "
                         "exones quedaron sin lecturas. Que un gen no tenga variantes no quiere "
                         "decir que se haya podido mirar.", ""]
    lineas += [f"Un exón está cubierto si ≥ {cobertura.FRACCION_MINIMA:.0%} de sus bases tiene "
               f"≥ {cobertura.PROFUNDIDAD_MINIMA} lecturas (el mismo mínimo que se le pide a una "
               "variante). Exones del transcrito MANE Select, incluidos los de UTR.", "",
               "| Gen | Estado | Exones cubiertos | Profundidad media | Bases ≥ 10× | Exones con poca cobertura |",
               "|---|---|---|---|---|---|"]
    for _, g in genes.iterrows():
        fraccion = "—" if pd.isna(g["fraccion_10x"]) else f"{g['fraccion_10x']:.1%}"
        lineas.append(f"| {g['gen']} | {cobertura.ESTADOS[g['estado']]} | {g['exones_cubiertos']} | "
                      f"{g['profundidad_media']:.1f}× | {fraccion} | {g['exones_sin_cubrir'] or '—'} |")
    lineas.append("")
    lineas += [f"- **{g['gen']}:** {g['conclusion']}" for _, g in genes.iterrows()]
    return lineas + [""]


def escribir_markdown(tabla, ruta, nombre_vcf):
    lineas = [f"# Reporte de variantes TCR-CD3: `{nombre_vcf}`", "", f"> {AVISO}", "",
              "## Resumen", "",
              f"- Variantes en el VCF: **{len(tabla)}**",
              f"- Pasan el control de calidad (QUAL ≥ {CALIDAD_MINIMA}, DP ≥ {PROFUNDIDAD_MINIMA}): "
              f"**{(tabla['calidad_ok'] == 'PASA').sum()}**",
              f"- Encontradas en ClinVar: **{tabla['en_clinvar'].sum()}**",
              f"- Anotadas con VEP (no están en ClinVar): **{(tabla['anotada_con'] == 'VEP').sum()}**"
              + (f" · {tabla.attrs['aviso_vep']}" if tabla.attrs.get("aviso_vep") else ""),
              f"- Alelos descartados porque el paciente no los tiene (genotipo 0/0, "
              f"o el otro ALT de un 0/2): **{tabla.attrs.get('descartadas', 0)}**", "",
              "| Prioridad | Variantes |", "|---|---|"]
    for p in ORDEN_PRIORIDAD:
        n = (tabla["prioridad"] == p).sum()
        if n:
            lineas.append(f"| {p} | {n} |")
    lineas.append("")
    lineas += lineas_cobertura(tabla)

    resumen = tabla.attrs.get("resumen_genes")
    if resumen is not None and not resumen.empty:
        lineas += ["## Interpretación por gen", "",
                   "Las enfermedades de los 4 genes son autosómicas recesivas: se necesitan las dos "
                   "copias del gen alteradas para que aparezca la enfermedad.", "",
                   "| Gen | Enfermedad (OMIM) | Herencia | Variantes Alta | Interpretación | Cobertura |",
                   "|---|---|---|---|---|---|"]
        for _, g in resumen.iterrows():
            lineas.append(f"| {g['gen']} | {g['enfermedad']} ({g['OMIM']}) | {g['herencia']} | "
                          f"{g['variantes_alta']} | {g['interpretacion']} | {g.get('cobertura') or '—'} |")
        lineas.append("")
        poblacion = tabla.attrs.get("poblacion")
        if poblacion and "riesgo_familiar" in resumen:
            lineas += [f"### Riesgo familiar (población de origen: "
                       f"{poblaciones.POBLACIONES.get(poblacion, poblacion)})", "",
                       "Si la pareja es de la misma población. Calculado con las frecuencias de los "
                       "alelos patogénicos de ClinVar en gnomAD v4 (Hardy-Weinberg; las poblaciones "
                       "de gnomAD son grupos de ancestría genética, no nacionalidades).", ""]
            for _, g in resumen.iterrows():
                if g["riesgo_familiar"]:
                    lineas.append(f"- **{g['gen']}** ({g['interpretacion']}): {g['riesgo_familiar']}")
            lineas.append("")

    for p in ORDEN_PRIORIDAD:
        grupo = tabla[tabla["prioridad"] == p]
        if grupo.empty:
            continue
        lineas += [f"## Prioridad: {p}", ""]
        for _, v in grupo.iterrows():
            titulo = f"{titulo_gen(v)} {texto(v['hgvs_p'], texto(v['hgvs_c'], ''))}".strip()
            lineas += [
                f"### {titulo} · chr{v['cromosoma']}:{v['posicion']} {v['ref']}>{v['alt']}", "",
                f"- **Motivo:** {v['motivo']}",
                f"- **Calidad:** QUAL {texto(v['calidad'])}, DP {texto(v['profundidad'])}, "
                f"{v['cigosidad']} ({texto(v['genotipo'])}) → {v['calidad_ok']}",
            ]
            if linea_fase(v):
                lineas.append(f"- **Fase:** {linea_fase(v)}")
            if v["anotada_con"]:
                lineas += [
                    f"- **Cambio:** {texto(v['hgvs_c'])} · {texto(v['hgvs_p'])} ({v['consecuencia']})",
                    f"- **Región de la proteína:** {texto(v['regiones'], 'fuera de las regiones anotadas')}"
                    + (f" · ★ núcleo del ITAM ({v['nucleo_ITAM']})" if v["nucleo_ITAM"] else ""),
                ]
            if v["en_clinvar"]:
                lineas += [
                    f"- **ClinVar:** {v['ClinicalSignificance']} ({v['ReviewStatus']}) · "
                    f"[VariationID {int(v['VariationID'])}]"
                    f"(https://www.ncbi.nlm.nih.gov/clinvar/variation/{int(v['VariationID'])}/)",
                    f"- **Condición asociada:** {texto(v['PhenotypeList'])}",
                ]
            if v["anotada_con"] == "VEP":
                lineas.append(f"- **VEP:** {linea_vep(v)}")
            if v["anotada_con"] and linea_cambio(v):
                lineas.append(f"- **Cambio de aminoácido:** {linea_cambio(v)}")
            if v["anotada_con"] and v["conservada"]:
                lineas.append(f"- **Conservación:** {linea_conservacion(v)}")
            if v["gen"] and linea_gnomad(v):
                lineas.append(f"- **Frecuencia en gnomAD:** {linea_gnomad(v)}")
            if v["anotada_con"] and linea_acmg(v):
                lineas.append(f"- **ACMG bayesiano** (no cambia la prioridad): {linea_acmg(v)}")
            if v["enfermedad"] and not ref_no_coincide(v):
                lineas.append(f"- **Enfermedad del gen:** {v['enfermedad']} · OMIM {v['OMIM']} · "
                              f"herencia {v['herencia'].lower()} (ClinGen: {v['validez_ClinGen'].lower()})")
            if v["nota_herencia"]:
                lineas.append(f"- **Interpretación (herencia):** {v['nota_herencia']}")
            lineas.append("")
    ruta.write_text("\n".join(lineas), encoding="utf-8")


def agregar_cobertura(tabla, ruta_cobertura):
    """
    Lee la cobertura de mosdepth (cobertura.py) y la guarda en tabla.attrs:
    cobertura_genes (estado por gen y qué se puede concluir) y cobertura_exones.
    """
    exones, genes = cobertura.evaluar(cobertura.leer_mosdepth(ruta_cobertura))
    pasan = tabla[tabla["calidad_ok"] == "PASA"].groupby("gen").size()
    genes["conclusion"] = [cobertura.conclusion(estado, int(pasan.get(gen, 0)))
                           for gen, estado in zip(genes["gen"], genes["estado"])]
    tabla.attrs["cobertura_genes"] = genes
    tabla.attrs["cobertura_exones"] = exones
    resumen = tabla.attrs.get("resumen_genes")
    if resumen is not None and not resumen.empty:
        estado = dict(zip(genes["gen"], genes["estado"].map(cobertura.ESTADOS)))
        resumen["cobertura"] = resumen["gen"].map(estado).fillna("")
        # Portador con exones sin cubrir: la segunda variante podría estar justo ahí
        sin_cubrir = dict(zip(genes["gen"], genes["exones_sin_cubrir"]))
        portador = resumen["interpretacion"].str.startswith("Portador")
        for indice in resumen.index[portador & (resumen["cobertura"] != "Evaluable")]:
            gen = resumen.at[indice, "gen"]
            nota = (f" Ojo: hay exones con poca cobertura ({sin_cubrir[gen]}); la segunda "
                    "variante podría estar en ellos sin haberse detectado.")
            resumen.at[indice, "explicacion"] += nota
            altas = (tabla["gen"] == gen) & (tabla["prioridad"] == "Alta")
            tabla.loc[altas, "nota_herencia"] = tabla.loc[altas, "nota_herencia"] + nota
    return tabla


def generar_reporte(ruta_vcf, usar_vep=False, poblacion=None, ruta_cobertura=None):
    """
    Todo el proceso para un VCF. Devuelve la tabla (la usa también la interfaz).
    usar_vep=True anota con la API de VEP las variantes que no están en ClinVar
    (envía sus coordenadas a Ensembl). Si la API falla, sigue sin VEP y lo avisa.
    poblacion: código de gnomAD de la población de origen del paciente (opcional,
    p. ej. "amr"); agrega el riesgo familiar a la interpretación por gen.
    ruta_cobertura: salida de mosdepth (paciente.regions.bed[.gz]; opcional): agrega
    el reporte del mapeo (cobertura por exón y por gen).
    """
    conocidas = pd.read_csv(VARIANTES_CONOCIDAS)
    vcf = leer_vcf(ruta_vcf)

    # Quitar los alelos que el paciente no tiene (0 copias). Si no hay genotipo,
    # no se puede saber y la variante se queda.
    no_presentes = vcf["copias_alt"] == 0
    descartadas = int(no_presentes.sum())
    vcf = vcf[~no_presentes].reset_index(drop=True)

    vcf["calidad_ok"] = vcf.apply(revisar_calidad, axis=1)
    vcf["cigosidad"] = vcf.apply(cigosidad, axis=1)

    tabla = anotar(vcf, conocidas)
    aviso_vep = ""
    if usar_vep:
        try:
            tabla = anotar_con_vep(tabla)
        except (urllib.error.URLError, TimeoutError, ValueError) as error:
            aviso_vep = f"No se pudo consultar VEP ({error}); quedan sin anotar."
    tabla[["prioridad", "motivo"]] = tabla.apply(lambda f: pd.Series(prioridad(f)), axis=1)
    # Probabilidad bayesiana de ACMG: se muestra al lado de la prioridad, no la cambia
    tabla = bayes_acmg.anotar(tabla)
    tabla["prioridad"] = pd.Categorical(tabla["prioridad"], ORDEN_PRIORIDAD, ordered=True)
    tabla = tabla.sort_values(["prioridad", "gen", "posicion"]).reset_index(drop=True)

    enfermedades = leer_enfermedades()
    tabla = agregar_enfermedades(tabla, enfermedades)
    tabla.attrs["descartadas"] = descartadas
    tabla.attrs["aviso_vep"] = aviso_vep
    tabla.attrs["poblacion"] = poblacion or ""
    tabla.attrs["resumen_genes"] = resumen_por_gen(tabla, enfermedades, poblacion)
    if ruta_cobertura:
        tabla = agregar_cobertura(tabla, ruta_cobertura)
    return tabla


def main():
    argumentos = sys.argv[1:]
    usar_vep = "--vep" in argumentos
    poblacion = next((a.split("=", 1)[1] for a in argumentos if a.startswith("--poblacion=")), None)
    ruta_cobertura = next((a.split("=", 1)[1] for a in argumentos if a.startswith("--cobertura=")), None)
    archivos = [a for a in argumentos if not a.startswith("--")]
    uso = ("Uso: python analisis/reporte.py <archivo.vcf> [--vep] [--poblacion=amr] "
           "[--cobertura=paciente.regions.bed.gz]\n"
           f"Poblaciones: {', '.join(poblaciones.POBLACIONES)}")
    if len(archivos) != 1 or (poblacion and poblacion not in poblaciones.POBLACIONES):
        raise SystemExit(uso)
    ruta_vcf = Path(archivos[0])
    if usar_vep:
        print(f"Aviso: {vep.AVISO_PRIVACIDAD}\n")
    if not VARIANTES_CONOCIDAS.exists():
        raise SystemExit(f"Falta {VARIANTES_CONOCIDAS}. Corre primero analisis/variantes_conocidas.py")

    tabla = generar_reporte(ruta_vcf, usar_vep=usar_vep, poblacion=poblacion,
                            ruta_cobertura=ruta_cobertura)

    nombre = ruta_vcf.name.removesuffix(".gz").removesuffix(".vcf")
    SALIDA.mkdir(exist_ok=True)
    tabla.to_csv(SALIDA / f"reporte_{nombre}.csv", index=False)
    escribir_markdown(tabla, SALIDA / f"reporte_{nombre}.md", ruta_vcf.name)

    print(f"Variantes en el VCF: {len(tabla)}")
    print(f"Pasan el control de calidad: {(tabla['calidad_ok'] == 'PASA').sum()}")
    print(f"Encontradas en ClinVar: {tabla['en_clinvar'].sum()}")
    if usar_vep:
        print(f"Anotadas con VEP: {(tabla['anotada_con'] == 'VEP').sum()}")
    if tabla.attrs["aviso_vep"]:
        print(f"Aviso: {tabla.attrs['aviso_vep']}")
    print(f"Alelos descartados (el paciente no los tiene): {tabla.attrs['descartadas']}\n")
    print(tabla[["prioridad", "gen", "hgvs_p", "hgvs_c", "cigosidad", "motivo"]].to_string(index=False))
    resumen = tabla.attrs["resumen_genes"]
    if not resumen.empty:
        print("\nInterpretación por gen (herencia):")
        print(resumen[["gen", "enfermedad", "variantes_alta", "interpretacion"]].to_string(index=False))
        if poblacion:
            print(f"\nRiesgo familiar (pareja de la población {poblaciones.POBLACIONES[poblacion]}):")
            for _, g in resumen.iterrows():
                if g["riesgo_familiar"]:
                    print(f"  {g['gen']}: {g['riesgo_familiar']}")
    genes_cobertura = tabla.attrs.get("cobertura_genes")
    if genes_cobertura is not None:
        print("\nReporte del mapeo (cobertura por gen):")
        for _, g in genes_cobertura.iterrows():
            print(f"  {g['gen']}: {cobertura.ESTADOS[g['estado']]} ({g['exones_cubiertos']} exones, "
                  f"{g['profundidad_media']:.1f}×) {g['exones_sin_cubrir']}")
    print(f"\nGuardado: {SALIDA / f'reporte_{nombre}.csv'}")
    print(f"Guardado: {SALIDA / f'reporte_{nombre}.md'}")


if __name__ == "__main__":
    main()
