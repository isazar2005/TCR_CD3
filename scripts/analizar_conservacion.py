#!/usr/bin/env python3

import re
from pathlib import Path

BASE = Path.home() / "proyecto_TCR_CD3"

VARIANTES = BASE / "datos" / "VUS_missense_posiciones_GRCh38_CD3.txt"
ALINEAMIENTOS = BASE / "resultados" / "alineamientos"
SALIDA = BASE / "resultados" / "conservacion_VUS_missense_GRCh38_CD3.txt"


def leer_fasta(path):
    secuencias = {}
    nombre = None
    secuencia = []

    with open(path) as f:
        for linea in f:
            linea = linea.strip()

            if linea.startswith(">"):
                if nombre is not None:
                    secuencias[nombre] = "".join(secuencia)

                nombre = linea
                secuencia = []
            else:
                secuencia.append(linea)

        if nombre is not None:
            secuencias[nombre] = "".join(secuencia)

    return secuencias


def identificar_especie(header):
    if "Homo sapiens" in header or "NP_932170.1" in header:
        return "Humano"
    elif "Mus musculus" in header:
        return "Ratón"
    elif "Rattus norvegicus" in header:
        return "Rata"
    else:
        return "Desconocido"


def aminoacido_3_letras(codigo):
    tabla = {
        "A": "Ala",
        "R": "Arg",
        "N": "Asn",
        "D": "Asp",
        "C": "Cys",
        "Q": "Gln",
        "E": "Glu",
        "G": "Gly",
        "H": "His",
        "I": "Ile",
        "L": "Leu",
        "K": "Lys",
        "M": "Met",
        "F": "Phe",
        "P": "Pro",
        "S": "Ser",
        "T": "Thr",
        "W": "Trp",
        "Y": "Tyr",
        "V": "Val"
    }

    return tabla.get(codigo, codigo)


# ---------------------------------------------------------
# Cargar variantes
# ---------------------------------------------------------

variantes = []

with open(VARIANTES) as f:
    encabezado = f.readline().strip().split("\t")

    for linea in f:
        campos = linea.strip().split("\t")

        if len(campos) < 7:
            continue

        gen = campos[0]
        variation_id = campos[1]
        transcript = campos[2]
        cdna = campos[3]
        posicion = int(campos[4])
        aa_original = campos[5]
        aa_nuevo = campos[6]

        variantes.append({
            "gene": gen,
            "variation_id": variation_id,
            "transcript": transcript,
            "cdna": cdna,
            "position": posicion,
            "aa_original": aa_original,
            "aa_nuevo": aa_nuevo
        })


resultados = []

# ---------------------------------------------------------
# Analizar cada gen
# ---------------------------------------------------------

for gene in sorted(set(v["gene"] for v in variantes)):

    archivo = ALINEAMIENTOS / f"{gene}_alineamiento.fasta"

    if not archivo.exists():
        print(f"ADVERTENCIA: no existe {archivo}")
        continue

    secuencias = leer_fasta(archivo)

    humano = None
    raton = None
    rata = None

    for header, seq in secuencias.items():

        especie = identificar_especie(header)

        if especie == "Humano":
            humano = seq
        elif especie == "Ratón":
            raton = seq
        elif especie == "Rata":
            rata = seq

    if humano is None or raton is None or rata is None:
        print(f"ADVERTENCIA: faltan especies en {gene}")
        continue

    # Variantes de este gen
    variantes_gen = [v for v in variantes if v["gene"] == gene]

    # -----------------------------------------------------
    # Para cada variante
    # -----------------------------------------------------

    for v in variantes_gen:

        posicion_humana = v["position"]

        # Convertir posición de proteína humana a columna
        # del alineamiento
        contador_residuos = 0
        columna = None

        for i, aa in enumerate(humano):

            if aa != "-":
                contador_residuos += 1

            if contador_residuos == posicion_humana:
                columna = i
                break

        if columna is None:
            print(
                f"ADVERTENCIA: no se encontró posición "
                f"{posicion_humana} en {v['variation_id']}"
            )
            continue

        aa_humano = humano[columna]
        aa_raton = raton[columna]
        aa_rata = rata[columna]

        # -------------------------------------------------
        # Conservación
        # -------------------------------------------------

        conservados = 0

        if aa_raton == aa_humano:
            conservados += 1

        if aa_rata == aa_humano:
            conservados += 1

        if conservados == 2:
            conservacion = "Conservado en 3 especies"
        elif conservados == 1:
            conservacion = "Conservado en 2 especies"
        else:
            conservacion = "No conservado"

        resultados.append([
            v["gene"],
            v["variation_id"],
            v["transcript"],
            v["cdna"],
            v["position"],
            v["aa_original"],
            v["aa_nuevo"],
            aa_humano,
            aa_raton,
            aa_rata,
            conservados + 1,
            conservacion
        ])


# ---------------------------------------------------------
# Guardar resultados
# ---------------------------------------------------------

with open(SALIDA, "w") as f:

    f.write(
        "GeneSymbol\tVariationID\tTranscript\tcDNA\t"
        "Position\tAA_original\tAA_nuevo\t"
        "AA_humano\tAA_raton\tAA_rata\t"
        "N_especies_conservado\tConservacion\n"
    )

    for r in resultados:
        f.write("\t".join(map(str, r)) + "\n")


print()
print("==========================================")
print("ANÁLISIS DE CONSERVACIÓN COMPLETADO")
print("==========================================")
print(f"Variantes analizadas: {len(resultados)}")
print(f"Archivo de salida: {SALIDA}")
