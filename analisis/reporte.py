"""
Reporte de variantes del complejo TCR-CD3 a partir de un VCF.

Entra: un VCF en coordenadas GRCh38 (el de prueba, o el que entregue Bioinformática).
Sale:  un reporte por variante con su calidad, gen, cambio en la proteína, región,
       clasificación en ClinVar y una prioridad para revisarla.

Uso (desde la carpeta principal del proyecto):
  python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf

Genera en resultados/:
  reporte_<nombre>.csv   tabla completa
  reporte_<nombre>.md    reporte legible, una ficha por variante

Necesita datos/ejemplos/variantes_conocidas.csv (python analisis/variantes_conocidas.py).
"""

import gzip
import sys
from pathlib import Path

import pandas as pd

VARIANTES_CONOCIDAS = Path("datos/ejemplos/variantes_conocidas.csv")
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
def leer_vcf(ruta):
    """
    Lee un VCF (puede estar comprimido .gz) y devuelve una fila por variante.
    Si una línea tiene varios alelos alternativos (ALT = "A,T"), se separan.
    Si hay una muestra, saca su genotipo (GT) y su profundidad (DP).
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
            for alt in alts.split(","):
                filas.append({
                    "cromosoma": chrom.removeprefix("chr"),
                    "posicion": int(pos),
                    "id": ident,
                    "ref": ref,
                    "alt": alt,
                    "calidad": None if qual == "." else float(qual),
                    "filtro_vcf": filtro,
                    "profundidad": None if profundidad in (None, ".") else int(profundidad),
                    "genotipo": muestra.get("GT"),
                })
    return pd.DataFrame(filas)


# ---------------------------------------------------------------------------
# 2. Control de calidad
# ---------------------------------------------------------------------------
def revisar_calidad(fila):
    """Devuelve 'PASA' o el motivo por el que la variante no es confiable."""
    motivos = []
    if fila["filtro_vcf"] not in ("PASS", "."):
        motivos.append(f"filtro del VCF: {fila['filtro_vcf']}")
    if pd.notna(fila["calidad"]) and fila["calidad"] < CALIDAD_MINIMA:
        motivos.append(f"QUAL {fila['calidad']:.0f} < {CALIDAD_MINIMA}")
    if pd.notna(fila["profundidad"]) and fila["profundidad"] < PROFUNDIDAD_MINIMA:
        motivos.append(f"DP {fila['profundidad']:.0f} < {PROFUNDIDAD_MINIMA}")
    return "PASA" if not motivos else "; ".join(motivos)


def cigosidad(gt):
    """'0/1' -> heterocigota, '1/1' -> homocigota."""
    if not isinstance(gt, str):
        return "desconocida"
    alelos = gt.replace("|", "/").split("/")
    if "." in alelos:
        return "desconocida"
    if len(set(alelos)) == 1:
        return "homocigota" if alelos[0] != "0" else "referencia"
    return "heterocigota"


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
                "regiones", "tirosina_ITAM", "nucleo_ITAM", "PhenotypeList"]
    tabla = vcf.merge(conocidas[columnas],
                      left_on=["cromosoma", "posicion", "ref", "alt"],
                      right_on=["cromosoma", "posicion", "ReferenceAlleleVCF", "AlternateAlleleVCF"],
                      how="left").drop(columns=["ReferenceAlleleVCF", "AlternateAlleleVCF"])
    tabla["en_clinvar"] = tabla["VariationID"].notna()

    # Las que no están en ClinVar: al menos decir en qué gen caen
    rangos = rangos_de_genes(conocidas)
    sin_gen = tabla["gen"].isna()
    tabla.loc[sin_gen, "gen"] = tabla[sin_gen].apply(gen_por_posicion, axis=1, rangos=rangos)
    tabla["tirosina_ITAM"] = tabla["tirosina_ITAM"].fillna(False).astype(bool)
    tabla["nucleo_ITAM"] = tabla["nucleo_ITAM"].fillna("")
    return tabla


# ---------------------------------------------------------------------------
# 4. Prioridad (reglas simples; base para el puntaje bayesiano más adelante)
# ---------------------------------------------------------------------------
TRUNCANTES = {"nonsense", "frameshift", "splicing", "perdida_inicio"}
SIN_CAMBIO_PROTEINA = {"sinonima", "intronica", "UTR_5", "UTR_3"}
REGIONES_CLAVE = {"ITAM", "transmembrana", "Ig-like", "peptido_senal"}


def prioridad(fila):
    """Devuelve (prioridad, motivo). Alta / Media / Baja / No evaluable / Fuera de los genes."""
    if fila["calidad_ok"] != "PASA":
        return "No evaluable", f"No pasa el control de calidad ({fila['calidad_ok']})"
    if pd.isna(fila["gen"]):
        return "Fuera de los genes", "No cae en CD3D, CD3E, CD3G ni CD247"
    if not fila["en_clinvar"]:
        return "Media", "No está en ClinVar: falta anotarla (cambio en la proteína pendiente)"

    grupo, consecuencia = fila["grupo"], fila["consecuencia"]
    # En regiones.csv la transmembrana tiene la descripción "helice"
    regiones = {"transmembrana" if r == "helice" else r for r in str(fila["regiones"]).split(";")}

    if grupo == "Patogenica":
        return "Alta", "Clasificada como patogénica en ClinVar"
    if fila["nucleo_ITAM"]:
        que = "la tirosina" if fila["nucleo_ITAM"].startswith("Y") else "la L/I (Y+3)"
        return "Alta", f"Cambia {que} de un YxxL/I del ITAM ({fila['nucleo_ITAM']})"
    if grupo == "Benigna":
        return "Baja", "Clasificada como benigna en ClinVar"
    if consecuencia in TRUNCANTES:
        return "Alta", f"Variante {consecuencia}: probablemente destruye la proteína"
    if consecuencia in ("missense", "inframe_indel") and regiones & REGIONES_CLAVE:
        return "Media", f"{consecuencia} en una región clave ({', '.join(sorted(regiones & REGIONES_CLAVE))})"
    if consecuencia in ("missense", "inframe_indel"):
        return "Media", f"{consecuencia} de significado incierto"
    if consecuencia == "perdida_stop":
        return "Media", "Pérdida del codón de parada: la proteína se alarga"
    if consecuencia in SIN_CAMBIO_PROTEINA:
        return "Baja", f"{consecuencia}: no cambia la proteína"
    # solo_genomica u otra: no sabemos qué le pasa a la proteína
    return "Media", f"{consecuencia}: efecto en la proteína sin determinar (revisar a mano)"


ORDEN_PRIORIDAD = ["Alta", "Media", "Baja", "No evaluable", "Fuera de los genes"]


# ---------------------------------------------------------------------------
# 5. Escribir el reporte
# ---------------------------------------------------------------------------
def texto(valor, si_falta="—"):
    if pd.isna(valor) or valor == "":
        return si_falta
    if isinstance(valor, float) and valor.is_integer():
        return str(int(valor))
    return str(valor).replace("helice", "transmembrana")


def escribir_markdown(tabla, ruta, nombre_vcf):
    lineas = [f"# Reporte de variantes TCR-CD3: `{nombre_vcf}`", "", f"> {AVISO}", "",
              "## Resumen", "",
              f"- Variantes en el VCF: **{len(tabla)}**",
              f"- Pasan el control de calidad (QUAL ≥ {CALIDAD_MINIMA}, DP ≥ {PROFUNDIDAD_MINIMA}): "
              f"**{(tabla['calidad_ok'] == 'PASA').sum()}**",
              f"- Encontradas en ClinVar: **{tabla['en_clinvar'].sum()}**", "",
              "| Prioridad | Variantes |", "|---|---|"]
    for p in ORDEN_PRIORIDAD:
        n = (tabla["prioridad"] == p).sum()
        if n:
            lineas.append(f"| {p} | {n} |")
    lineas.append("")

    for p in ORDEN_PRIORIDAD:
        grupo = tabla[tabla["prioridad"] == p]
        if grupo.empty:
            continue
        lineas += [f"## Prioridad: {p}", ""]
        for _, v in grupo.iterrows():
            titulo = f"{texto(v['gen'], '?')} {texto(v['hgvs_p'], texto(v['hgvs_c'], ''))}".strip()
            lineas += [
                f"### {titulo} · chr{v['cromosoma']}:{v['posicion']} {v['ref']}>{v['alt']}", "",
                f"- **Motivo:** {v['motivo']}",
                f"- **Calidad:** QUAL {texto(v['calidad'])}, DP {texto(v['profundidad'])}, "
                f"{v['cigosidad']} ({texto(v['genotipo'])}) → {v['calidad_ok']}",
            ]
            if v["en_clinvar"]:
                lineas += [
                    f"- **Cambio:** {texto(v['hgvs_c'])} · {texto(v['hgvs_p'])} ({v['consecuencia']})",
                    f"- **Región de la proteína:** {texto(v['regiones'], 'fuera de las regiones anotadas')}"
                    + (f" · ★ núcleo del ITAM ({v['nucleo_ITAM']})" if v["nucleo_ITAM"] else ""),
                    f"- **ClinVar:** {v['ClinicalSignificance']} ({v['ReviewStatus']}) · "
                    f"[VariationID {int(v['VariationID'])}]"
                    f"(https://www.ncbi.nlm.nih.gov/clinvar/variation/{int(v['VariationID'])}/)",
                    f"- **Condición asociada:** {texto(v['PhenotypeList'])}",
                ]
            lineas.append("")
    ruta.write_text("\n".join(lineas), encoding="utf-8")


def generar_reporte(ruta_vcf):
    """Todo el proceso para un VCF. Devuelve la tabla (la usa también la interfaz)."""
    conocidas = pd.read_csv(VARIANTES_CONOCIDAS)
    vcf = leer_vcf(ruta_vcf)
    vcf["calidad_ok"] = vcf.apply(revisar_calidad, axis=1)
    vcf["cigosidad"] = vcf["genotipo"].apply(cigosidad)

    tabla = anotar(vcf, conocidas)
    tabla[["prioridad", "motivo"]] = tabla.apply(lambda f: pd.Series(prioridad(f)), axis=1)
    tabla["prioridad"] = pd.Categorical(tabla["prioridad"], ORDEN_PRIORIDAD, ordered=True)
    return tabla.sort_values(["prioridad", "gen", "posicion"]).reset_index(drop=True)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Uso: python analisis/reporte.py <archivo.vcf>")
    ruta_vcf = Path(sys.argv[1])
    if not VARIANTES_CONOCIDAS.exists():
        raise SystemExit(f"Falta {VARIANTES_CONOCIDAS}. Corre primero analisis/variantes_conocidas.py")

    tabla = generar_reporte(ruta_vcf)

    nombre = ruta_vcf.name.removesuffix(".gz").removesuffix(".vcf")
    SALIDA.mkdir(exist_ok=True)
    tabla.to_csv(SALIDA / f"reporte_{nombre}.csv", index=False)
    escribir_markdown(tabla, SALIDA / f"reporte_{nombre}.md", ruta_vcf.name)

    print(f"Variantes en el VCF: {len(tabla)}")
    print(f"Pasan el control de calidad: {(tabla['calidad_ok'] == 'PASA').sum()}")
    print(f"Encontradas en ClinVar: {tabla['en_clinvar'].sum()}\n")
    print(tabla[["prioridad", "gen", "hgvs_p", "hgvs_c", "cigosidad", "motivo"]].to_string(index=False))
    print(f"\nGuardado: {SALIDA / f'reporte_{nombre}.csv'}")
    print(f"Guardado: {SALIDA / f'reporte_{nombre}.md'}")


if __name__ == "__main__":
    main()
