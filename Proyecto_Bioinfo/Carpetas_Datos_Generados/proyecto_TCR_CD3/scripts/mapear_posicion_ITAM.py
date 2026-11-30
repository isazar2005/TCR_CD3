#!/usr/bin/env python3

import csv
import re

archivo_entrada = "resultados/VUS_50_conservadas_ITAM.txt"
archivo_salida = "resultados/VUS_50_mapeadas_ITAM.txt"

# Coordenadas de los ITAM según la proteína humana de referencia
itam_regions = {
    "CD3D": [(138, 166)],
    "CD3E": [(178, 205)],
    "CD3G": [(149, 177)],
    "CD247": [(61, 89), (100, 128), (131, 159)]
}

def cargar_fasta(ruta):
    secuencia = ""
    with open(ruta) as f:
        for linea in f:
            if not linea.startswith(">"):
                secuencia += linea.strip()
    return secuencia


# Secuencias de referencia
secuencias = {
    "CD3D": cargar_fasta("resultados/secuencias/CD3D.fasta"),
    "CD3E": cargar_fasta("resultados/secuencias/CD3E.fasta"),
    "CD3G": cargar_fasta("resultados/secuencias/CD3G.fasta"),
    "CD247": cargar_fasta("resultados/secuencias/CD247.fasta")
}


def identificar_itam(gene, posicion):
    for i, (inicio, fin) in enumerate(itam_regions[gene], start=1):
        if inicio <= posicion <= fin:
            posicion_itam = posicion - inicio + 1
            longitud_itam = fin - inicio + 1

            return i, inicio, fin, posicion_itam, longitud_itam

    return None, None, None, None, None


def analizar_motivo(secuencia, inicio, fin, posicion):
    """

    Determina:

    - residuo original
    - posición relativa dentro del ITAM
    - si corresponde a una tirosina
    - si corresponde al residuo inmediatamente posterior a una tirosina
    """

    region = secuencia[inicio - 1:fin]

    posicion_relativa = posicion - inicio + 1

    residuo_original = secuencia[posicion - 1]

    es_tirosina = residuo_original == "Y"

    despues_de_Y = False

    # Si el residuo está inmediatamente después de una Y
    if posicion > inicio:
        residuo_anterior = secuencia[posicion - 2]
        if residuo_anterior == "Y":
            despues_de_Y = True

    # Buscar las dos tirosinas del ITAM
    posiciones_Y = []

    for i, aa in enumerate(region, start=1):
        if aa == "Y":
            posiciones_Y.append(i)

    return (
        region,
        posicion_relativa,
        residuo_original,
        es_tirosina,
        despues_de_Y,
        posiciones_Y
    )


with open(archivo_entrada, newline="") as entrada:
    lector = csv.DictReader(entrada, delimiter="\t")

    campos = lector.fieldnames + [
        "ITAM",
        "Inicio_ITAM",
        "Fin_ITAM",
        "Posicion_relativa_ITAM",
        "Longitud_ITAM",
        "Secuencia_ITAM",
        "Tirosinas_ITAM",
        "Residuo_es_Tirosina",
        "Inmediatamente_despues_de_Y"
    ]

    with open(archivo_salida, "w", newline="") as salida:
        escritor = csv.DictWriter(
            salida,
            fieldnames=campos,
            delimiter="\t"
        )

        escritor.writeheader()

        for fila in lector:

            gene = fila["GeneSymbol"]
            posicion = int(fila["Position"])

            itam, inicio, fin, pos_rel, longitud = identificar_itam(
                gene,
                posicion
            )

            if itam is None:
                continue

            (
                region,
                posicion_relativa,
                residuo_original,
                es_tirosina,
                despues_de_Y,
                posiciones_Y
            ) = analizar_motivo(
                secuencias[gene],
                inicio,
                fin,
                posicion
            )

            fila["ITAM"] = f"ITAM{itam}"
            fila["Inicio_ITAM"] = inicio
            fila["Fin_ITAM"] = fin
            fila["Posicion_relativa_ITAM"] = posicion_relativa
            fila["Longitud_ITAM"] = longitud
            fila["Secuencia_ITAM"] = region
            fila["Tirosinas_ITAM"] = ",".join(
                map(str, posiciones_Y)
            )
            fila["Residuo_es_Tirosina"] = (
                "Sí" if es_tirosina else "No"
            )
            fila["Inmediatamente_despues_de_Y"] = (
                "Sí" if despues_de_Y else "No"
            )

            escritor.writerow(fila)

