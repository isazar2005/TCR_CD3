"""
Reporte del mapeo: ¿cuántas lecturas cubren cada exón de los 4 genes?

Por qué importa: un VCF solo trae las posiciones donde se encontró una variante.
Si un exón casi no tiene lecturas, no aparece ninguna variante ahí, pero eso NO
quiere decir que no la haya: no se pudo mirar. Por eso cada gen se marca como
evaluable, parcial o no evaluable, y un gen sin variantes pero mal cubierto sale
como "no se puede descartar" y no como normal.

Entrada: la salida de mosdepth (Pedersen y Quinlan, 2018) sobre el BAM del paciente,
con el BED de exones MANE de Bioinformática:

  mosdepth --by exones_MANE_GRCh38.bed --thresholds 10,20,30 -n paciente paciente.bam

  paciente.regions.bed.gz     cromosoma, inicio, fin, nombre del exón, profundidad media
  paciente.thresholds.bed.gz  bases de cada exón con ≥ 10, ≥ 20 y ≥ 30 lecturas

Reglas (provisionales: hay que justificarlas con Bioinformática para Nanopore):
  - Una base está "cubierta" con ≥ 10 lecturas, el mismo mínimo de profundidad (DP)
    que se le pide a una variante en reporte.py.
  - Un exón está cubierto si ≥ 95 % de sus bases lo están (un promedio alto puede
    esconder un hueco, por eso se usan los umbrales y no solo la media).
    Sin el archivo de umbrales se usa la media: ≥ 20 lecturas (el doble del mínimo).
  - Gen evaluable: todos sus exones cubiertos. Parcial: algunos. No evaluable: ninguno.
  Se cuentan todos los exones, también los que son solo UTR.

Uso:
  python analisis/cobertura.py datos/ejemplos/paciente_prueba.regions.bed
  python analisis/cobertura.py simular     # genera la cobertura simulada de ejemplo
  python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf --cobertura=datos/ejemplos/paciente_prueba.regions.bed
"""

import gzip
import sys
from pathlib import Path

import pandas as pd

EXONES = Path("datos/referencias/exones_MANE_GRCh38.tsv")
# Ejemplo simulado. mosdepth escribe .bed.gz, pero aquí se guarda sin comprimir porque
# el repositorio no sube archivos .gz; leer_mosdepth acepta las dos formas
EJEMPLO = Path("datos/ejemplos/paciente_prueba")   # + .regions.bed y .thresholds.bed

PROFUNDIDAD_MINIMA = 10      # lecturas por base (igual que DP ≥ 10 de reporte.py)
FRACCION_MINIMA = 0.95       # de las bases del exón
MEDIA_SIN_UMBRALES = 20      # si no hay archivo de umbrales
GENES = ["CD3D", "CD3E", "CD3G", "CD247"]

ESTADOS = {
    "evaluable": "Evaluable",
    "parcial": "Parcial",
    "no_evaluable": "No evaluable",
}


# ---------------------------------------------------------------------------
# 1. Leer la salida de mosdepth
# ---------------------------------------------------------------------------
def abrir(ruta):
    ruta = Path(ruta)
    return gzip.open(ruta, "rt") if ruta.suffix == ".gz" else open(ruta)


def ruta_umbrales(ruta_regiones):
    """paciente.regions.bed.gz → paciente.thresholds.bed.gz (si existe)."""
    ruta = Path(str(ruta_regiones).replace(".regions.bed", ".thresholds.bed"))
    return ruta if ruta.exists() and ruta != Path(ruta_regiones) else None


def nombre_exon(nombre):
    """'CD3D|ENST00000300692.9|exon2' → ('CD3D', 2)."""
    partes = nombre.split("|")
    return partes[0], int(partes[-1].removeprefix("exon"))


def leer_mosdepth(ruta_regiones, ruta_de_umbrales=None):
    """
    Una fila por exón: gen, exon, cromosoma, inicio, fin (BED: 0-based, fin exclusivo),
    largo, profundidad_media y, si hay umbrales, fraccion_10x (bases con ≥ 10 lecturas).
    """
    with abrir(ruta_regiones) as archivo:
        regiones = pd.read_csv(archivo, sep="\t", header=None, comment="#",
                               names=["cromosoma", "inicio", "fin", "nombre", "profundidad_media"])
    regiones[["gen", "exon"]] = [nombre_exon(n) for n in regiones["nombre"]]
    regiones["largo"] = regiones["fin"] - regiones["inicio"]

    ruta_de_umbrales = ruta_de_umbrales or ruta_umbrales(ruta_regiones)
    if ruta_de_umbrales:
        with abrir(ruta_de_umbrales) as archivo:
            umbrales = pd.read_csv(archivo, sep="\t")
        umbrales = umbrales.rename(columns={"#chrom": "cromosoma", "start": "inicio",
                                            "end": "fin", "region": "nombre"})
        columna = f"{PROFUNDIDAD_MINIMA}X"
        if columna not in umbrales:
            raise ValueError(f"El archivo de umbrales no tiene la columna {columna}: "
                             f"correr mosdepth con --thresholds {PROFUNDIDAD_MINIMA},20,30")
        regiones = regiones.merge(umbrales[["cromosoma", "inicio", "fin", columna]],
                                  on=["cromosoma", "inicio", "fin"], how="left")
        regiones["fraccion_10x"] = regiones[columna] / regiones["largo"]
        regiones = regiones.drop(columns=columna)
    else:
        regiones["fraccion_10x"] = float("nan")
    return regiones.drop(columns="nombre")


# ---------------------------------------------------------------------------
# 2. Decidir
# ---------------------------------------------------------------------------
def exon_cubierto(fila):
    if pd.notna(fila["fraccion_10x"]):
        return fila["fraccion_10x"] >= FRACCION_MINIMA
    return fila["profundidad_media"] >= MEDIA_SIN_UMBRALES


def evaluar(exones):
    """
    Agrega 'cubierto' a cada exón y devuelve (exones, genes). En genes: una fila por
    gen con profundidad media (ponderada por el largo de cada exón), fracción de bases
    con ≥ 10 lecturas, exones cubiertos, estado y los exones que faltan.
    """
    exones = exones.copy()
    exones["cubierto"] = exones.apply(exon_cubierto, axis=1)
    filas = []
    for gen in GENES:
        del_gen = exones[exones["gen"] == gen].sort_values("exon")
        if del_gen.empty:
            filas.append({"gen": gen, "estado": "no_evaluable", "exones_cubiertos": "0 de ?",
                          "profundidad_media": 0.0, "fraccion_10x": float("nan"),
                          "exones_sin_cubrir": "el gen no está en el archivo de cobertura"})
            continue
        cubiertos = int(del_gen["cubierto"].sum())
        if cubiertos == len(del_gen):
            estado = "evaluable"
        elif cubiertos == 0:
            estado = "no_evaluable"
        else:
            estado = "parcial"
        largo = del_gen["largo"].sum()
        filas.append({
            "gen": gen, "estado": estado,
            "exones_cubiertos": f"{cubiertos} de {len(del_gen)}",
            "profundidad_media": round((del_gen["profundidad_media"] * del_gen["largo"]).sum() / largo, 1),
            "fraccion_10x": round((del_gen["fraccion_10x"] * del_gen["largo"]).sum() / largo, 3),
            "exones_sin_cubrir": ", ".join(texto_exon(f) for _, f in del_gen[~del_gen["cubierto"]].iterrows()),
        })
    return exones, pd.DataFrame(filas)


def texto_exon(fila):
    """'exón 3 (6.2×, 40 % ≥ 10×)'."""
    partes = [f"{fila['profundidad_media']:.1f}×"]
    if pd.notna(fila["fraccion_10x"]):
        partes.append(f"{fila['fraccion_10x']:.0%} ≥ {PROFUNDIDAD_MINIMA}×")
    return f"exón {fila['exon']} ({', '.join(partes)})"


def conclusion(estado, variantes_que_pasan):
    """Qué se puede decir de un gen según su cobertura y si tiene variantes."""
    if estado == "evaluable":
        if variantes_que_pasan:
            return "Bien cubierto: las variantes del gen se pueden interpretar."
        return "Bien cubierto y sin variantes que pasen la calidad."
    if estado == "parcial":
        return ("Hay exones con poca cobertura: en ellos no se puede descartar una variante "
                "(la ausencia de variantes ahí no quiere decir que no las haya).")
    return ("No evaluable: casi no hay lecturas. No se puede decir nada del gen, ni siquiera "
            "que no tenga variantes.")


# ---------------------------------------------------------------------------
# 3. Cobertura simulada de ejemplo (para paciente_prueba.vcf)
# ---------------------------------------------------------------------------
# Escenario: casi todo a ~30× (lo esperable de Nanopore en un genoma), pero dos
# exones de CD247 con pocas lecturas, y el exón 2 de CD3E con un hueco: la media
# es aceptable pero un tercio de sus bases tiene < 10 lecturas.
SIMULACION = {   # (gen, exón): (profundidad media, fracción de bases ≥ 10×, ≥ 20×, ≥ 30×)
    ("CD247", 2): (5.8, 0.21, 0.0, 0.0),
    ("CD247", 3): (7.4, 0.35, 0.05, 0.0),
    ("CD3E", 2): (18.2, 0.66, 0.52, 0.30),
}
NORMAL = (31.0, 1.0, 0.97, 0.55)


def simular():
    exones = pd.read_csv(EXONES, sep="\t", dtype={"Chromosome": str})
    regiones, umbrales = [], ["#chrom\tstart\tend\tregion\t10X\t20X\t30X"]
    for _, e in exones.sort_values(["Chromosome", "Start_GRCh38"]).iterrows():
        cromosoma, inicio, fin = f"chr{e['Chromosome']}", e["Start_GRCh38"] - 1, e["End_GRCh38"]
        nombre = f"{e['Gene']}|{e['Ensembl_MANE']}|exon{e['Exon_rank_transcript']}"
        media, *fracciones = SIMULACION.get((e["Gene"], e["Exon_rank_transcript"]), NORMAL)
        largo = fin - inicio
        regiones.append(f"{cromosoma}\t{inicio}\t{fin}\t{nombre}\t{media:.2f}")
        umbrales.append(f"{cromosoma}\t{inicio}\t{fin}\t{nombre}\t"
                        + "\t".join(str(round(f * largo)) for f in fracciones))
    Path(f"{EJEMPLO}.regions.bed").write_text("\n".join(regiones) + "\n")
    Path(f"{EJEMPLO}.thresholds.bed").write_text("\n".join(umbrales) + "\n")
    print(f"Guardado: {EJEMPLO}.regions.bed y {EJEMPLO}.thresholds.bed (simulados)")


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Uso: python analisis/cobertura.py <paciente.regions.bed.gz> | simular")
    if sys.argv[1] == "simular":
        simular()
        return
    exones, genes = evaluar(leer_mosdepth(sys.argv[1]))
    genes["estado"] = genes["estado"].map(ESTADOS)
    print(genes.to_string(index=False))


if __name__ == "__main__":
    main()
