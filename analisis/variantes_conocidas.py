"""
Variantes conocidas del complejo TCR-CD3 desde ClinVar.

Lee variant_summary.txt.gz de ClinVar, se queda con CD3D, CD3E, CD3G y CD247
en GRCh38, clasifica cada variante y la cruza con regiones.csv.

Genera:
  datos/ejemplos/variantes_conocidas.csv   tabla anotada
  datos/ejemplos/variantes_conocidas.vcf   VCF de prueba (reemplaza al de Bioinformática
                                           mientras el pipeline de Nanopore no esté listo)

Uso (desde la carpeta principal del proyecto):
  python analisis/variantes_conocidas.py

Antes hay que descargar ClinVar (no se sube a GitHub por su tamaño):
  wget -P datos/clinvar https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
"""

import math
import re
from pathlib import Path

import pandas as pd
from Bio.Align import substitution_matrices

# ---------------------------------------------------------------------------
# Rutas y parámetros
# ---------------------------------------------------------------------------
CLINVAR = Path("datos/clinvar/variant_summary.txt.gz")
REGIONES = Path("datos/regiones_funcionales/regiones.csv")
REFERENCIAS = Path("datos/referencias")
ESTRUCTURAS = Path("datos/estructuras")
CONSERVACION = Path("datos/ortologos/conservacion_por_posicion.csv")
MODELO = Path("datos/modelo/probabilidad_cd3.csv")   # lo genera modelo_patogenicidad.py
SALIDA = Path("datos/ejemplos")

GENES = ["CD3D", "CD3E", "CD3G", "CD247"]
ENSAMBLAJE = "GRCh38"

# Solo estas columnas de ClinVar (el archivo completo tiene ~40)
COLUMNAS = [
    "VariationID", "GeneSymbol", "Type", "Name", "ClinicalSignificance",
    "ReviewStatus", "PhenotypeList", "Assembly", "Chromosome",
    "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF",
]

# Código de 3 letras → 1 letra (para comparar con el FASTA)
AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*",
}


# ---------------------------------------------------------------------------
# 1. Leer y filtrar ClinVar
# ---------------------------------------------------------------------------
def gen_cd3(simbolos):
    """
    El gen CD3 de un GeneSymbol de ClinVar, o None si no hay ninguno.
    A veces ClinVar lista varios símbolos separados por ";"
    (ej. "CD3G;LOC126861358": el gen y un elemento regulador que se solapa con él).
    """
    for simbolo in str(simbolos).split(";"):
        if simbolo in GENES:
            return simbolo
    return None


def leer_clinvar(ruta):
    """Lee ClinVar por pedazos y se queda solo con los 4 genes en GRCh38."""
    pedazos = []
    for pedazo in pd.read_csv(ruta, sep="\t", usecols=COLUMNAS, dtype=str,
                              chunksize=200_000):
        # Primero un filtro rápido por texto; después se revisa cada símbolo
        candidatas = pedazo[(pedazo["Assembly"] == ENSAMBLAJE)
                            & pedazo["GeneSymbol"].str.contains("CD3|CD247", na=False)].copy()
        candidatas["GeneSymbol"] = candidatas["GeneSymbol"].apply(gen_cd3)
        pedazos.append(candidatas.dropna(subset=["GeneSymbol"]))
    return pd.concat(pedazos, ignore_index=True)


# ---------------------------------------------------------------------------
# 2. Separar el nombre de la variante
#    Ejemplo: "NM_000733.4(CD3E):c.520C>T (p.Arg174Ter)"
# ---------------------------------------------------------------------------
PATRON_NOMBRE = re.compile(
    r"^(?P<transcrito>[NX]M_\d+\.\d+)\([^)]*\):(?P<hgvs_c>c\.[^ ]+)"
    r"(?: \((?P<hgvs_p>p\.[^)]+)\))?"
)
PATRON_PROTEINA = re.compile(r"^p\.(?P<aa_ref>[A-Z][a-z]{2})(?P<posicion>\d+)")


def separar_nombre(nombre):
    """Devuelve transcrito, cambio en el ADN (c.) y cambio en la proteína (p.)."""
    m = PATRON_NOMBRE.match(str(nombre))
    if not m:
        return pd.Series({"transcrito": None, "hgvs_c": None, "hgvs_p": None})
    return pd.Series(m.groupdict())


def posicion_proteina(hgvs_p):
    """De 'p.Tyr188Cys' saca ('Tyr', 188). Si no aplica, (None, None)."""
    if not isinstance(hgvs_p, str):
        return pd.Series({"aa_ref": None, "posicion_proteina": None})
    m = PATRON_PROTEINA.match(hgvs_p)
    if not m:
        return pd.Series({"aa_ref": None, "posicion_proteina": None})
    return pd.Series({"aa_ref": m["aa_ref"], "posicion_proteina": int(m["posicion"])})


# ---------------------------------------------------------------------------
# 3. Clasificar
# ---------------------------------------------------------------------------
def grupo_clinico(significado):
    """Agrupa la clasificación de ClinVar en 5 grupos (mismo criterio que Bioinformática)."""
    s = str(significado)
    if "onflicting" in s:
        return "Conflicto"
    if "enign" in s:
        return "Benigna"
    if "athogenic" in s:
        return "Patogenica"
    if "ncertain" in s:
        return "VUS"
    return "Sin_clasificar"


def consecuencia(hgvs_c, hgvs_p):
    """Tipo de cambio, leyendo la nomenclatura HGVS."""
    p = hgvs_p if isinstance(hgvs_p, str) else ""
    c = hgvs_c if isinstance(hgvs_c, str) else ""

    if p:
        if p.endswith("=") or "=" in p:
            return "sinonima"
        if "fs" in p:
            return "frameshift"
        if "ext" in p or p.startswith("p.Ter"):
            # ej. p.Ter208GlnextTer5 o p.Ter165Tyr: el codón de parada es el original y
            # cambia a un aminoácido, así que se pierde (corregido el 6 de diciembre:
            # p.Ter165Tyr salía como nonsense)
            return "perdida_stop"
        if "Ter" in p or p.endswith("*"):
            return "nonsense"
        # Solo la metionina 1: "p.Met1Val" sí, "p.Met119Thr" no (es missense)
        if re.match(r"p\.Met1(?!\d)", p):
            return "perdida_inicio"
        if re.search(r"del|ins|dup", p):
            return "inframe_indel"
        return "missense"

    # Sin cambio en la proteína: mirar el cambio en el ADN
    if re.match(r"c\.-", c):
        return "UTR_5"
    if re.match(r"c\.\*", c):
        return "UTR_3"
    return consecuencia_intronica(c)


def consecuencia_intronica(c):
    """
    Clasifica un cambio en el ADN sin cambio en la proteína según su distancia al exón.
    En HGVS, "c.274+5G>A" es la base 5 del intrón después del exón que termina en c.274
    (sitio donador); "c.275-3C>T" es la base 3 del intrón antes del exón que empieza en
    c.275 (sitio aceptor).

      splicing         ±1 o ±2: el GT del donador o el AG del aceptor (casi siempre
                       rompe el splicing); o un rango que cruza del exón al intrón
      region_splicing  donador +3 a +6, o aceptor -3: el resto de la secuencia consenso
                       (GT-RAGT en el donador, YAG en el aceptor); puede alterar el splicing
      intronica        más lejos dentro del intrón

    La región consenso se eligió así (5 de diciembre) porque en ClinVar las variantes de
    donador +3 a +6 y aceptor -3 son 2 patogénicas, 12 VUS y 2 benignas, mientras que de
    -4 a -8 y +7/+8 son 56 benignas de 62. Las bases del exón junto al borde no se pueden
    reconocer solo con la notación c. (haría falta la estructura de exones).
    """
    posiciones = re.match(r"c\.([\d+\-_]+)", c)
    if not posiciones:
        return "otra"
    extremos = posiciones.group(1).split("_")   # "70_79+5" -> ["70", "79+5"]

    distancias = []   # (signo, distancia al exón) de cada extremo dentro del intrón
    en_exon = 0       # extremos que caen en el exón
    for extremo in extremos:
        m = re.fullmatch(r"\d+([+-])(\d+)", extremo)
        if m:
            distancias.append((m.group(1), int(m.group(2))))
        else:
            en_exon += 1

    if not distancias:
        return "otra"
    if en_exon:
        return "splicing"   # el rango cruza el borde exón-intrón (ej. c.70_79+5del)
    if any(d <= 2 for _, d in distancias):
        return "splicing"
    if any((signo == "+" and d <= 6) or (signo == "-" and d == 3) for signo, d in distancias):
        return "region_splicing"
    return "intronica"


# ---------------------------------------------------------------------------
# 4. Cruzar con regiones.csv y con el FASTA
# ---------------------------------------------------------------------------
def secuencia_desde_pdb(ruta):
    """Lee la secuencia del modelo de AlphaFold (un aminoácido por carbono alfa)."""
    tres_a_una = {k.upper(): v for k, v in AA3.items()}
    residuos = {}
    for linea in ruta.read_text().splitlines():
        if linea.startswith("ATOM") and linea[12:16].strip() == "CA":
            residuos[int(linea[22:26])] = tres_a_una.get(linea[17:20], "X")
    return "".join(residuos[i] for i in sorted(residuos))


def leer_secuencias(regiones):
    """
    Secuencia de cada proteína → {gen: secuencia}.
    Usa el FASTA de datos/referencias/; si falta, la saca del modelo de AlphaFold
    (misma numeración, ya verificada). Devuelve también de dónde salió cada una.
    """
    secuencias, origen = {}, {}
    for gen in GENES:
        fasta = REFERENCIAS / f"{gen}_proteina.fasta"
        if fasta.exists():
            lineas = fasta.read_text().splitlines()
            secuencias[gen] = "".join(l.strip() for l in lineas if not l.startswith(">"))
            origen[gen] = "FASTA"
            continue
        uniprot = regiones.loc[regiones["gen"] == gen, "uniprot"]
        if uniprot.empty:
            continue
        modelos = sorted(ESTRUCTURAS.glob(f"AF-{uniprot.iloc[0]}-F1-model_v*.pdb"))
        if modelos:
            secuencias[gen] = secuencia_desde_pdb(modelos[-1])
            origen[gen] = "AlphaFold"
    return secuencias, origen


def tirosinas_yxxl(fila, secuencia):
    """
    Posiciones de las tirosinas que siguen el patrón YxxL/I dentro de un ITAM
    (una fila de regiones.csv), en orden.
    """
    posiciones = []
    for pos in range(fila["inicio"], fila["fin"] + 1):
        # pos está numerada desde 1; en Python la cadena empieza en 0
        if secuencia[pos - 1] == "Y" and pos + 2 < len(secuencia) and secuencia[pos + 2] in "LI":
            posiciones.append(pos)
    return posiciones


def tirosinas_canonicas_itam(regiones, secuencias):
    """
    Tirosinas de los ITAM que siguen el patrón YxxL/I → {gen: {posiciones}}.
    Un ITAM es YxxL/I – (6 a 8 aa) – YxxL/I: solo esas tirosinas se fosforilan.
    Otras tirosinas que caen dentro del rango del ITAM (como la Y64 de CD3ζ) no cuentan.
    """
    resultado = {}
    for _, fila in regiones[regiones["descripcion"] == "ITAM"].iterrows():
        sec = secuencias.get(fila["gen"])
        if sec is None:
            continue
        resultado.setdefault(fila["gen"], set()).update(tirosinas_yxxl(fila, sec))
    return resultado


def nucleo_itam(regiones, secuencias):
    """
    Posiciones del núcleo de cada YxxL/I → {gen: {posición: etiqueta}}.
    La tirosina (Y) se fosforila y la L/I en Y+3 es parte de lo que reconoce
    ZAP-70. Cada ITAM tiene dos: el primero (Y1, L/I1) y el segundo (Y2, L/I2).
    Se cuenta dentro de cada ITAM, para que un ITAM raro no corra la numeración de los demás.
    """
    resultado = {}
    for _, fila in regiones[regiones["descripcion"] == "ITAM"].iterrows():
        gen = fila["gen"]
        sec = secuencias.get(gen)
        if sec is None:
            continue
        tirosinas = tirosinas_yxxl(fila, sec)
        if len(tirosinas) != 2:
            print(f"Aviso: el ITAM de {gen} ({fila['inicio']}–{fila['fin']}) tiene "
                  f"{len(tirosinas)} YxxL/I; se esperaban 2.")
        for n, y in enumerate(tirosinas, start=1):
            resultado.setdefault(gen, {})[y] = f"Y{n}"
            resultado[gen][y + 3] = f"{sec[y + 2]}{n}"   # L o I, en Y+3
    return resultado


def marcar_nucleo(fila, nucleo):
    """Etiqueta del núcleo del ITAM que cambia la variante ('' si no toca ninguno)."""
    pos = fila["posicion_proteina"]
    if pd.isna(pos) or str(fila["hgvs_p"]).endswith("="):
        return ""   # sin posición, o sinónima (el aminoácido no cambia)
    return nucleo.get(fila["GeneSymbol"], {}).get(int(pos), "")


def anotar_regiones(fila, regiones):
    """Lista de regiones del CSV en las que cae la posición (pueden ser varias)."""
    pos = fila["posicion_proteina"]
    if pd.isna(pos):
        return ""
    r = regiones[(regiones["gen"] == fila["GeneSymbol"]) &
                 (regiones["inicio"] <= pos) & (regiones["fin"] >= pos)]
    nombres = [d if isinstance(d, str) and d else t
               for t, d in zip(r["tipo"], r["descripcion"])]
    return ";".join(nombres)


def tirosina_itam(fila, tirosinas):
    """True si la variante cambia una de las tirosinas canónicas (YxxL/I) de un ITAM."""
    pos = fila["posicion_proteina"]
    if pd.isna(pos) or fila["aa_ref"] != "Tyr":
        return False
    if str(fila["hgvs_p"]).endswith("="):
        return False  # sinónima: la tirosina no cambia
    return int(pos) in tirosinas.get(fila["GeneSymbol"], set())


def revisar_fasta(fila, secuencias):
    """
    Compara el aminoácido de referencia de ClinVar con el FASTA canónico.
    Si no coinciden, el transcrito de ClinVar no corresponde a la isoforma
    canónica (o la numeración está corrida).
    """
    sec = secuencias.get(fila["GeneSymbol"])
    pos = fila["posicion_proteina"]
    if sec is None or pd.isna(pos) or fila["aa_ref"] not in AA3:
        return "sin_revisar"
    pos = int(pos)
    if fila["aa_ref"] == "Ter" and pos == len(sec) + 1:
        return "ok"  # el codón de parada va justo después del último aminoácido
    if pos > len(sec):
        return "fuera_de_rango"
    return "ok" if sec[pos - 1] == AA3[fila["aa_ref"]] else "NO_COINCIDE"


# ---------------------------------------------------------------------------
# 5. Escribir el VCF de prueba
# ---------------------------------------------------------------------------
def escribir_vcf(tabla, ruta):
    """VCF mínimo (formato 4.2) con las variantes que tienen coordenadas."""
    v = tabla.dropna(subset=["PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"])
    v = v[(v["PositionVCF"] != "-1") & (v["ReferenceAlleleVCF"] != "na")
          & (v["AlternateAlleleVCF"] != "na")].copy()
    v["pos"] = v["PositionVCF"].astype(int)
    v["chrom"] = "chr" + v["Chromosome"]
    v = v.sort_values(["chrom", "pos"])

    with open(ruta, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##reference={ENSAMBLAJE}\n")
        f.write("##source=ClinVar variant_summary (variantes_conocidas.py)\n")
        for chrom in sorted(v["chrom"].unique()):
            f.write(f"##contig=<ID={chrom}>\n")
        f.write('##INFO=<ID=GENE,Number=1,Type=String,Description="Gen">\n')
        f.write('##INFO=<ID=GRUPO,Number=1,Type=String,Description="Grupo clinico (ClinVar)">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, x in v.iterrows():
            f.write(f"{x['chrom']}\t{x['pos']}\tclinvar{x['VariationID']}\t"
                    f"{x['ReferenceAlleleVCF']}\t{x['AlternateAlleleVCF']}\t.\tPASS\t"
                    f"GENE={x['GeneSymbol']};GRUPO={x['grupo']}\n")
    return len(v)


# ---------------------------------------------------------------------------
# 4b. Qué tan distinto es el aminoácido nuevo (solo missense)
# ---------------------------------------------------------------------------
# BLOSUM62: cuántas veces se ve ese cambio en proteínas parecidas, comparado con el azar
# (Henikoff y Henikoff, 1992). Positivo = cambio frecuente en la evolución (L↔I = 2);
# negativo = raro (L→P = −3). Biopython trae la matriz.
BLOSUM62 = substitution_matrices.load("BLOSUM62")

# Grantham (1974): distancia fisicoquímica entre dos aminoácidos, de 5 (L↔I) a 215 (C↔W).
# Se calcula con 3 propiedades de cada aminoácido: composición (c, átomos que no son de
# carbono en la cadena lateral), polaridad (p) y volumen (v).
#   D = 50.723 · √(1.833·Δc² + 0.1018·Δp² + 0.000399·Δv²)
# Con esta fórmula salen los valores de la tabla del artículo (±1 por redondeo).
PROPIEDADES_GRANTHAM = {   # aminoácido: (composición, polaridad, volumen)
    "A": (0.00, 8.1, 31), "R": (0.65, 10.5, 124), "N": (1.33, 11.6, 56), "D": (1.38, 13.0, 54),
    "C": (2.75, 5.5, 55), "Q": (0.89, 10.5, 85), "E": (0.92, 12.3, 83), "G": (0.74, 9.0, 3),
    "H": (0.58, 10.4, 96), "I": (0.00, 5.2, 111), "L": (0.00, 4.9, 111), "K": (0.33, 11.3, 119),
    "M": (0.00, 5.7, 105), "F": (0.00, 5.2, 132), "P": (0.39, 8.0, 32.5), "S": (1.42, 9.2, 32),
    "T": (0.71, 8.6, 61), "W": (0.13, 5.4, 170), "Y": (0.20, 6.2, 136), "V": (0.00, 5.9, 84),
}

# Clases de Li, Wu y Luo (1984) según la distancia de Grantham
CLASES_GRANTHAM = [(50, "conservador"), (100, "moderadamente conservador"),
                   (150, "moderadamente radical"), (float("inf"), "radical")]

PATRON_MISSENSE = re.compile(r"^p\.[A-Z][a-z]{2}\d+(?P<aa_alt>[A-Z][a-z]{2})$")


def distancia_grantham(aa1, aa2):
    """Distancia de Grantham entre dos aminoácidos (código de 1 letra), redondeada."""
    c1, p1, v1 = PROPIEDADES_GRANTHAM[aa1]
    c2, p2, v2 = PROPIEDADES_GRANTHAM[aa2]
    return round(50.723 * math.sqrt(1.833 * (c1 - c2) ** 2 + 0.1018 * (p1 - p2) ** 2
                                     + 0.000399 * (v1 - v2) ** 2))


def clase_grantham(distancia):
    for limite, nombre in CLASES_GRANTHAM:
        if distancia <= limite:
            return nombre


def cambio_aminoacido(fila):
    """
    Para una missense (p.Leu152Pro) devuelve el aminoácido nuevo, el puntaje BLOSUM62,
    la distancia de Grantham y su clase. Para lo demás, vacío.
    Ojo: son medidas del cambio en general, no de la posición. Leu→Pro sale
    "moderadamente conservador" (98), aunque una prolina rompe las hélices.
    """
    vacio = pd.Series({"aa_alt": None, "blosum62": pd.NA, "grantham": pd.NA, "tipo_cambio": ""})
    m = PATRON_MISSENSE.match(str(fila["hgvs_p"]))
    if fila["consecuencia"] != "missense" or not m or m["aa_alt"] not in AA3:
        return vacio
    original, nuevo = AA3[fila["aa_ref"]], AA3[m["aa_alt"]]
    distancia = distancia_grantham(original, nuevo)
    return pd.Series({"aa_alt": m["aa_alt"], "blosum62": int(BLOSUM62[original][nuevo]),
                      "grantham": distancia, "tipo_cambio": clase_grantham(distancia)})


def especies_similares(aa_humano, aa_ortologos):
    """
    Cuántas especies comparables tienen un aminoácido igual o PARECIDO al humano
    (BLOSUM62 > 0: L↔I↔V, F↔Y, D↔E, K↔R, S↔T...). Los huecos (-) no cuentan.
    Ej.: humano L, 'Mm:L Rn:L Bt:L Gg:L Xt:I Tr:V' → 6 (cons_iguales sería 4).
    """
    if pd.isna(aa_humano) or pd.isna(aa_ortologos) or aa_humano not in PROPIEDADES_GRANTHAM:
        return pd.NA
    aminoacidos = [parte.split(":")[1] for parte in aa_ortologos.split()]
    return sum(1 for aa in aminoacidos if aa != "-" and BLOSUM62[aa_humano][aa] > 0)


COLUMNAS_CAMBIO = ["aa_alt", "blosum62", "grantham", "tipo_cambio", "prob_rf"]


def agregar_prob_rf(tabla):
    """
    Probabilidad del Random Forest (analisis/modelo_patogenicidad.py) para cada
    missense. El modelo ya se aplicó a todas las missense posibles de las 4
    proteínas, así que basta buscar (gen, posición, aminoácido original, nuevo).
    Sirve igual para las variantes que anota VEP. Si el modelo no se ha corrido, queda vacía.
    """
    if not MODELO.exists():
        tabla["prob_rf"] = pd.NA
        return tabla
    modelo = pd.read_csv(MODELO).set_index(["gen", "posicion_proteina", "aa_ref", "aa_alt"])["prob_rf"]
    claves = zip(tabla["GeneSymbol"], tabla["posicion_proteina"],
                 tabla["aa_ref"].map(AA3), tabla["aa_alt"].map(AA3))
    tabla["prob_rf"] = [modelo.get(clave, pd.NA) if pd.notna(clave[1]) else pd.NA for clave in claves]
    return tabla


# ---------------------------------------------------------------------------
# 5. Conservación evolutiva (la calcula analisis/conservacion.py)
# ---------------------------------------------------------------------------
COLUMNAS_CONSERVACION = [
    "aa_ortologos", "cons_iguales", "cons_similares", "cons_comparables", "cons_huecos",
    "cons_iguales_mamiferos", "cons_comparables_mamiferos", "conservacion",
    "conservada", "nota_alineamiento",
]

# Regla de "posición conservada" (decidida el 5 de diciembre, mirando la distribución):
# el aminoácido humano es idéntico en TODAS las especies comparables (sin hueco),
# y hay al menos 5 comparables de 6. Con 5 se permite un solo hueco, así que siempre
# hay al menos 2 especies no mamíferas comparables (los mamíferos son solo 3).
# Resultado con ClinVar (nov. 2026): 28 de 236 VUS missense y 1 de 10 benignas.
MINIMO_COMPARABLES = 5


def posicion_conservada(fila):
    """
    'si'             todas las especies comparables iguales al humano (y ≥ MINIMO_COMPARABLES)
    'no'             al menos una especie comparable tiene otro aminoácido
    'pocas_especies' hay menos de MINIMO_COMPARABLES especies comparables: no se decide
    ''               la variante no tiene posición en la proteína o no hay conservación
    Una posición 'no' conservada NO indica que la variante sea benigna: las 3 missense
    patogénicas de ClinVar (CD247 p.Gln70) están en una posición variable.
    """
    iguales, comparables = fila["cons_iguales"], fila["cons_comparables"]
    if pd.isna(comparables):
        return ""
    if comparables < MINIMO_COMPARABLES:
        return "pocas_especies"
    return "si" if iguales == comparables else "no"


def agregar_conservacion(tabla):
    """
    Une la conservación de cada posición de la proteína a las variantes que tienen
    posicion_proteina. Si conservacion.py todavía no se corrió, deja las columnas vacías.
    """
    if not CONSERVACION.exists():
        print(f"Aviso: no existe {CONSERVACION}; las columnas de conservación quedan vacías "
              f"(correr: python analisis/conservacion.py alinear)")
        for columna in COLUMNAS_CONSERVACION:
            tabla[columna] = pd.NA
        tabla["conservada"] = ""
        tabla["nota_alineamiento"] = ""
        return tabla

    conservacion = pd.read_csv(CONSERVACION, keep_default_na=False, na_values=[""])
    conservacion = conservacion.rename(columns={"gen": "GeneSymbol"})
    conservacion["posicion_proteina"] = conservacion["posicion_proteina"].astype("Int64")

    unida = tabla.merge(conservacion, on=["GeneSymbol", "posicion_proteina"], how="left")

    # Comprobación: el aminoácido humano del alineamiento debe ser el de ClinVar
    con_dato = unida["aa_humano"].notna() & unida["aa_ref"].notna()
    distintos = unida[con_dato & (unida["aa_humano"] != unida["aa_ref"].map(AA3))]
    if len(distintos):
        print(f"Aviso: {len(distintos)} variantes con aminoácido distinto al del alineamiento")

    # Además de idénticos: cuántas especies tienen un aminoácido parecido (BLOSUM62 > 0)
    unida["cons_similares"] = [especies_similares(aa, ortologos) for aa, ortologos
                               in zip(unida["aa_humano"], unida["aa_ortologos"])]
    for columna in COLUMNAS_CONSERVACION:
        if columna.startswith("cons_"):
            unida[columna] = unida[columna].astype("Int64")
    unida["nota_alineamiento"] = unida["nota_alineamiento"].fillna("")
    unida["conservada"] = unida.apply(posicion_conservada, axis=1)
    return unida.drop(columns="aa_humano")


# ---------------------------------------------------------------------------
# 6. Anotación de la proteína (la usa también reporte.py para las variantes de VEP)
# ---------------------------------------------------------------------------
def anotar_proteina(tabla):
    """
    A partir de GeneSymbol, hgvs_c y hgvs_p agrega: aa_ref, posicion_proteina,
    consecuencia, regiones, tirosina_ITAM, nucleo_ITAM, revision_fasta, el cambio
    de aminoácido (aa_alt, BLOSUM62, Grantham) y la conservación. Así las variantes de ClinVar y las que anota VEP pasan por
    las mismas reglas.
    """
    tabla = tabla.reset_index(drop=True)
    tabla = pd.concat([tabla.drop(columns=["aa_ref", "posicion_proteina"], errors="ignore"),
                       tabla["hgvs_p"].apply(posicion_proteina)], axis=1)
    tabla["posicion_proteina"] = tabla["posicion_proteina"].astype("Int64")
    tabla["consecuencia"] = [consecuencia(c, p) for c, p in zip(tabla["hgvs_c"], tabla["hgvs_p"])]

    regiones = pd.read_csv(REGIONES)
    secuencias, _origen = leer_secuencias(regiones)
    tirosinas = tirosinas_canonicas_itam(regiones, secuencias)
    tabla["regiones"] = tabla.apply(anotar_regiones, axis=1, regiones=regiones)
    tabla["tirosina_ITAM"] = tabla.apply(tirosina_itam, axis=1, tirosinas=tirosinas)
    nucleo = nucleo_itam(regiones, secuencias)
    tabla["nucleo_ITAM"] = tabla.apply(marcar_nucleo, axis=1, nucleo=nucleo)
    tabla["revision_fasta"] = tabla.apply(revisar_fasta, axis=1, secuencias=secuencias)
    tabla = pd.concat([tabla.drop(columns=COLUMNAS_CAMBIO, errors="ignore"),
                       tabla.apply(cambio_aminoacido, axis=1)], axis=1)
    tabla["blosum62"] = tabla["blosum62"].astype("Int64")
    tabla["grantham"] = tabla["grantham"].astype("Int64")
    tabla = agregar_prob_rf(tabla)
    return agregar_conservacion(tabla)


# ---------------------------------------------------------------------------
# Programa principal
# ---------------------------------------------------------------------------
def main():
    if not CLINVAR.exists():
        raise SystemExit(f"No se encontró {CLINVAR}. Descárgalo primero (ver el inicio del script).")

    tabla = leer_clinvar(CLINVAR)
    print(f"Variantes en {', '.join(GENES)} ({ENSAMBLAJE}): {len(tabla)}")

    tabla = pd.concat([tabla, tabla["Name"].apply(separar_nombre)], axis=1)
    tabla["grupo"] = tabla["ClinicalSignificance"].apply(grupo_clinico)
    tabla = anotar_proteina(tabla)
    # Variantes que ClinVar describe solo en coordenadas genómicas
    # (ej. "NC_000011.10:g.118343086G>A"): no hay cambio en el transcrito para leer
    solo_g = tabla["Name"].str.startswith("NC_", na=False) & tabla["hgvs_c"].isna()
    tabla.loc[solo_g, "consecuencia"] = "solo_genomica"
    # Frecuencia en gnomAD (poblaciones.py) y marco bayesiano de ACMG (no usa la
    # clasificación de ClinVar: se compara a ciegas). Se importan aquí y no arriba
    # porque no se necesitan para anotar_proteina (la usa también reporte.py)
    import bayes_acmg
    import poblaciones
    tabla = poblaciones.agregar_frecuencias(tabla, "Chromosome", "PositionVCF",
                                            "ReferenceAlleleVCF", "AlternateAlleleVCF")
    tabla = bayes_acmg.anotar(tabla)

    # Para el resumen de la terminal
    regiones = pd.read_csv(REGIONES)
    secuencias, origen = leer_secuencias(regiones)
    tirosinas = tirosinas_canonicas_itam(regiones, secuencias)

    columnas_salida = [
        "GeneSymbol", "VariationID", "Name", "transcrito", "hgvs_c", "hgvs_p",
        "aa_ref", "posicion_proteina", "consecuencia", "grupo",
        "ClinicalSignificance", "ReviewStatus", "regiones", "tirosina_ITAM",
        "nucleo_ITAM", "revision_fasta", *COLUMNAS_CAMBIO, *COLUMNAS_CONSERVACION,
        "en_gnomad", "af_gnomad", "af_max_poblacion", "poblacion_max",
        "evidencia_acmg", "prob_posterior", "clase_acmg", "PhenotypeList",
        "Chromosome", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF",
    ]
    SALIDA.mkdir(parents=True, exist_ok=True)
    tabla[columnas_salida].rename(columns={"GeneSymbol": "gen", "Name": "nombre_clinvar"}).to_csv(
        SALIDA / "variantes_conocidas.csv", index=False)
    n_vcf = escribir_vcf(tabla, SALIDA / "variantes_conocidas.vcf")

    # ---- Resumen en la terminal ----
    print("\nGrupo clínico por gen:")
    print(pd.crosstab(tabla["GeneSymbol"], tabla["grupo"], margins=True, margins_name="Total"))
    print("\nConsecuencia por grupo clínico:")
    print(pd.crosstab(tabla["consecuencia"], tabla["grupo"], margins=True, margins_name="Total"))
    print("\nTirosinas canónicas de los ITAM (YxxL/I):")
    for gen in GENES:
        posiciones = ", ".join(f"Y{p}" for p in sorted(tirosinas.get(gen, [])))
        print(f"  {gen}: {posiciones or 'sin secuencia'}  (secuencia de {origen.get(gen, '—')})")
    print(f"Variantes que cambian una de esas tirosinas: {tabla['tirosina_ITAM'].sum()}")
    itam = tabla[tabla["nucleo_ITAM"] != ""]
    print(f"Variantes en el núcleo del ITAM (Y o L/I de cada YxxL/I): {len(itam)}")
    for _, x in itam.iterrows():
        print(f"  {x['GeneSymbol']} {x['hgvs_p']} · {x['nucleo_ITAM']} · {x['grupo']}")
    print("\nMarco bayesiano de ACMG (sin usar ClinVar) contra la clasificación de ClinVar:")
    print(pd.crosstab(tabla["clase_acmg"], tabla["grupo"], margins=True, margins_name="Total").to_string())
    print("\nRevisión contra el FASTA canónico:")
    print(tabla["revision_fasta"].value_counts().to_string())
    transcritos = tabla.dropna(subset=["transcrito"]).groupby("GeneSymbol")["transcrito"].unique()
    print("\nTranscritos usados por ClinVar:")
    for gen, ts in transcritos.items():
        print(f"  {gen}: {', '.join(ts)}")
    print(f"\nGuardado: {SALIDA / 'variantes_conocidas.csv'}")
    print(f"Guardado: {SALIDA / 'variantes_conocidas.vcf'} ({n_vcf} variantes)")


if __name__ == "__main__":
    main()
