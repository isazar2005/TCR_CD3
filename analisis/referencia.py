"""
Secuencia de referencia GRCh38 de las regiones de los 4 genes, guardada en el
repositorio, para comprobar la REF de un VCF SIN enviar las variantes a ningún lado.

Por qué: si la REF del VCF no es la base de GRCh38 en esa posición, el VCF está en
otro ensamblaje (GRCh37) o mal formado, y todo lo demás sale mal. Antes esto solo se
comprobaba con VEP, que manda las coordenadas del paciente a Ensembl. Ahora se baja
UNA vez la secuencia pública de las 2 regiones (solo se piden esas coordenadas fijas,
que son las mismas para cualquier paciente) y la comparación se hace aquí.

Regiones: del primer al último exón MANE de cada cromosoma (exones_MANE_GRCh38.tsv),
con 5 kb de margen para el promotor y los extremos:
  11q23.3  CD3E, CD3D y CD3G (están juntos)
  1q24.2   CD247

Uso (desde la carpeta principal del proyecto):
  python analisis/referencia.py descargar    # una vez (API de Ensembl) → datos/referencias/
  python analisis/referencia.py comprobar    # compara con las REF de las 930 de ClinVar

Genera:
  datos/referencias/grch38_regiones_cd3.fa         secuencia (FASTA, ~160 kb)
  datos/referencias/registro_grch38.txt            fecha, URL y versión de Ensembl
"""

import json
import sys
import urllib.request
from datetime import date
from pathlib import Path

import pandas as pd

EXONES = Path("datos/referencias/exones_MANE_GRCh38.tsv")
SECUENCIA = Path("datos/referencias/grch38_regiones_cd3.fa")
REGISTRO = Path("datos/referencias/registro_grch38.txt")
VARIANTES_CONOCIDAS = Path("datos/ejemplos/variantes_conocidas.csv")

SERVIDOR = "https://rest.ensembl.org"
MARGEN = 5_000   # pb a cada lado del primer y el último exón

_secuencias = None


# ---------------------------------------------------------------------------
# 1. Descargar (una vez)
# ---------------------------------------------------------------------------
def regiones_a_descargar():
    """[(cromosoma, inicio, fin)], 1-based e inclusivas, una por cromosoma."""
    exones = pd.read_csv(EXONES, sep="\t", dtype={"Chromosome": str})
    por_cromosoma = exones.groupby("Chromosome").agg(inicio=("Start_GRCh38", "min"),
                                                      fin=("End_GRCh38", "max"))
    return [(cromosoma, int(fila.inicio) - MARGEN, int(fila.fin) + MARGEN)
            for cromosoma, fila in por_cromosoma.iterrows()]


def pedir(ruta, tipo="text/plain"):
    pedido = urllib.request.Request(SERVIDOR + ruta, headers={"Content-Type": tipo})
    with urllib.request.urlopen(pedido, timeout=120) as respuesta:
        return respuesta.read().decode()


def descargar():
    lineas_fasta, lineas_registro = [], []
    version = ", ".join(map(str, json.loads(pedir("/info/data", "application/json"))["releases"]))
    for cromosoma, inicio, fin in regiones_a_descargar():
        ruta = f"/sequence/region/human/{cromosoma}:{inicio}..{fin}:1?coord_system_version=GRCh38"
        secuencia = pedir(ruta).strip().upper()
        if len(secuencia) != fin - inicio + 1:
            raise SystemExit(f"La secuencia de {cromosoma} tiene {len(secuencia)} pb y no "
                             f"{fin - inicio + 1}")
        lineas_fasta.append(f">{cromosoma}:{inicio}-{fin} GRCh38 hebra +")
        lineas_fasta += [secuencia[i:i + 60] for i in range(0, len(secuencia), 60)]
        lineas_registro.append(f"  {cromosoma}:{inicio}-{fin} ({len(secuencia):,} pb)  {SERVIDOR}{ruta}")
    SECUENCIA.write_text("\n".join(lineas_fasta) + "\n")
    REGISTRO.write_text(
        f"Fecha de descarga: {date.today()}\n"
        f"Fuente: API REST de Ensembl, release {version}, ensamblaje GRCh38 (hebra +)\n"
        f"Regiones: del primer al último exón MANE de cada cromosoma ± {MARGEN} pb\n"
        + "\n".join(lineas_registro) + "\n")
    print(f"Guardado: {SECUENCIA} y {REGISTRO}")


# ---------------------------------------------------------------------------
# 2. Leer y consultar
# ---------------------------------------------------------------------------
def leer_secuencias():
    """{cromosoma: (posición de la primera base, secuencia)}; {} si no se ha descargado."""
    global _secuencias
    if _secuencias is None:
        _secuencias = {}
        if SECUENCIA.exists():
            encabezado, partes = None, []
            for linea in SECUENCIA.read_text().splitlines() + [">fin"]:
                if linea.startswith(">"):
                    if encabezado:
                        cromosoma, rango = encabezado.split()[0].split(":")
                        _secuencias[cromosoma] = (int(rango.split("-")[0]), "".join(partes))
                    encabezado, partes = linea[1:], []
                else:
                    partes.append(linea.strip())
    return _secuencias


def base_de_referencia(cromosoma, posicion, largo=1):
    """
    Las bases de GRCh38 desde 'posicion' (1-based), o "" si caen fuera de las regiones
    guardadas. Ej.: base_de_referencia("11", 118340370) → "C".
    """
    secuencias = leer_secuencias()
    cromosoma = str(cromosoma).removeprefix("chr")
    if cromosoma not in secuencias or pd.isna(posicion):
        return ""
    primera, secuencia = secuencias[cromosoma]
    desde = int(posicion) - primera
    if desde < 0 or desde + largo > len(secuencia):
        return ""
    return secuencia[desde:desde + largo]


def ref_del_genoma(cromosoma, posicion, ref):
    """La REF que debería tener el VCF (del mismo largo que la del VCF), o ""."""
    if pd.isna(ref) or not str(ref).isalpha():
        return ""
    return base_de_referencia(cromosoma, posicion, len(str(ref)))


# ---------------------------------------------------------------------------
# 3. Comprobar la secuencia guardada contra ClinVar
# ---------------------------------------------------------------------------
def comprobar():
    """Las REF de las variantes de ClinVar deben ser exactamente la secuencia guardada."""
    conocidas = pd.read_csv(VARIANTES_CONOCIDAS, dtype={"Chromosome": str})
    conocidas = conocidas[conocidas["ReferenceAlleleVCF"].fillna("").str.fullmatch(r"[ACGT]+")]
    genoma = [ref_del_genoma(c, p, r) for c, p, r in zip(
        conocidas["Chromosome"], conocidas["PositionVCF"], conocidas["ReferenceAlleleVCF"])]
    iguales = sum(g == r for g, r in zip(genoma, conocidas["ReferenceAlleleVCF"]))
    fuera = sum(g == "" for g in genoma)
    print(f"Variantes de ClinVar con REF: {len(conocidas)}")
    print(f"  REF igual a la secuencia guardada: {iguales}")
    print(f"  fuera de las regiones guardadas: {fuera}")
    print(f"  distintas: {len(conocidas) - iguales - fuera}")
    return iguales, fuera, len(conocidas)


if __name__ == "__main__":
    paso = sys.argv[1] if len(sys.argv) > 1 else ""
    if paso == "descargar":
        descargar()
    elif paso == "comprobar":
        comprobar()
    else:
        raise SystemExit("Uso: python analisis/referencia.py descargar|comprobar")
