#!/usr/bin/env python3

from pathlib import Path
from Bio import AlignIO
import csv
import re

# ============================================================
# CONFIGURACIÓN
# ============================================================

BASE = Path.home() / "proyecto_TCR_CD3"

archivo_variantes = BASE / "datos/VUS_missense_posiciones_GRCh38_CD3.txt"

alineamientos = {
    "CD247": BASE / "resultados/alineamientos_7especies/CD247_alineamiento_7especies.fasta",
    "CD3D":  BASE / "resultados/alineamientos_7especies/CD3D_alineamiento_7especies.fasta",
    "CD3E":  BASE / "resultados/alineamientos_7especies/CD3E_alineamiento_7especies.fasta",
    "CD3G":  BASE / "resultados/alineamientos_7especies/CD3G_alineamiento_7especies.fasta",
}

salida = BASE / "resultados/VUS_missense_conservacion_7especies_GRCh38_CD3.txt"


# ============================================================
# FUNCIONES
# ============================================================

def obtener_alineamiento_humano(alignment):
    """
    Identifica la secuencia humana dentro del alineamiento.
    """
    for record in alignment:
        header = record.description

        if (
            "Homo sapiens" in header
            or "_HUMAN" in header
            or "P20963" in header
            or "P04234" in header
            or "P07766" in header
            or "P09693" in header
        ):
            return record

    raise ValueError("No se encontró la secuencia humana.")


def clasificar_conservacion(aminoacido_humano, aminoacidos):
    """
    Compara el aminoácido humano con las demás especies.

    Los gaps se contabilizan por separado y NO se consideran
    automáticamente como falta de conservación.
    """

    no_gap = [aa for aa in aminoacidos if aa != "-"]

    gaps = aminoacidos.count("-")

    coincidencias = sum(
        aa == aminoacido_humano
        for aa in no_gap
    )

    total_sin_gap = len(no_gap)

    if gaps == 0 and coincidencias == 7:
        categoria = "Conservado 7/7"

    elif total_sin_gap > 0 and coincidencias >= 5:
        categoria = "Conservado >=5/7"

    elif total_sin_gap > 0 and coincidencias >= 3:
        categoria = "Conservación parcial"

    elif gaps > 0 and coincidencias >= 3:
        categoria = "Conservado con gap"

    elif gaps > 0:
        categoria = "Gap"

    else:
        categoria = "No conservado"

    return categoria, coincidencias, gaps


# ============================================================
# CARGAR ALINEAMIENTOS
# ============================================================

alineamientos_cargados = {}

for gen, archivo in alineamientos.items():

    if not archivo.exists():
        raise FileNotFoundError(
            f"No existe el alineamiento: {archivo}"
        )

    alignment = AlignIO.read(
        archivo,
        "fasta"
    )

    if len(alignment) != 7:
        raise ValueError(
            f"{gen}: se esperaban 7 secuencias, "
            f"pero se encontraron {len(alignment)}."
        )

    humano = obtener_alineamiento_humano(alignment)

    alineamientos_cargados[gen] = {
        "alignment": alignment,
        "humano": humano
    }

    print(
        f"{gen}: alineamiento cargado correctamente "
        f"({len(alignment)} especies)"
    )


# ============================================================
# PROCESAR VARIANTES
# ============================================================

resultados = []

with open(
    archivo_variantes,
    "r",
    encoding="utf-8"
) as f:

    reader = csv.DictReader(f, delimiter="\t")

    for fila in reader:

        gen = fila["GeneSymbol"]

        if gen not in alineamientos_cargados:
            continue

        posicion = int(fila["Position"])

        alignment = alineamientos_cargados[gen]["alignment"]
        humano = alineamientos_cargados[gen]["humano"]

        # ----------------------------------------------------
        # Mapear posición humana → columna del alineamiento
        # ----------------------------------------------------

        contador_humano = 0
        columna = None

        for i, aa in enumerate(humano.seq):

            if aa != "-":
                contador_humano += 1

            if contador_humano == posicion:
                columna = i
                break

        if columna is None:
            print(
                f"ADVERTENCIA: no se pudo mapear "
                f"{gen} posición {posicion}"
            )
            continue

        # ----------------------------------------------------
        # Aminoácidos de las 7 especies
        # ----------------------------------------------------

        aminoacidos = [
            record.seq[columna]
            for record in alignment
        ]

        aa_humano = str(humano.seq[columna])

        categoria, coincidencias, gaps = clasificar_conservacion(
            aa_humano,
            aminoacidos
        )

        resultados.append({
            "GeneSymbol": gen,
            "VariationID": fila["VariationID"],
            "Transcript": fila["Transcript"],
            "cDNA": fila["cDNA"],
            "Position": fila["Position"],
            "AA_original": fila["AA_original"],
            "AA_nuevo": fila["AA_nuevo"],
            "AA_humano": aa_humano,
            "AA_7_especies": ",".join(aminoacidos),
            "N_coincidencias_humano": coincidencias,
            "N_gaps": gaps,
            "Conservacion_7_especies": categoria
        })


# ============================================================
# GUARDAR RESULTADOS
# ============================================================

salida.parent.mkdir(
    parents=True,
    exist_ok=True
)

campos = [
    "GeneSymbol",
    "VariationID",
    "Transcript",
    "cDNA",
    "Position",
    "AA_original",
    "AA_nuevo",
    "AA_humano",
    "AA_7_especies",
    "N_coincidencias_humano",
    "N_gaps",
    "Conservacion_7_especies"
]

with open(
    salida,
    "w",
    encoding="utf-8",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=campos,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(resultados)


# ============================================================
# RESUMEN
# ============================================================

from collections import Counter

conteo = Counter(
    r["Conservacion_7_especies"]
    for r in resultados
)

print("\n==========================================")
print("RESUMEN DE CONSERVACIÓN")
print("==========================================")

print(
    f"Variantes analizadas: {len(resultados)}"
)

for categoria, cantidad in conteo.most_common():
    porcentaje = cantidad / len(resultados) * 100

    print(
        f"{categoria}: "
        f"{cantidad} "
        f"({porcentaje:.1f}%)"
    )

print("\nArchivo generado:")
print(salida)
