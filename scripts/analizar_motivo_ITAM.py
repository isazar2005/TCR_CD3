#!/usr/bin/env python3

import csv

entrada = "resultados/VUS_50_mapeadas_ITAM.txt"
salida = "resultados/VUS_50_analisis_motivo_ITAM.txt"


def encontrar_motivo_itam(secuencia):
    """
    Busca patrones YxxL/I dentro de la secuencia ITAM.
    Devuelve las posiciones relativas de las coincidencias.
    """

    motivos = []

    for i in range(len(secuencia) - 3):
        if (
            secuencia[i] == "Y"
            and secuencia[i + 3] in ["L", "I"]
        ):
            motivos.append(i + 1)

    return motivos


def clasificar_posicion(posicion, y1, hi1, y2, hi2):
    """
    Clasifica la posición de la variante respecto
    al motivo canónico YxxL/I ... YxxL/I.
    """

    if posicion == y1:
        return "Tirosina Y1"

    if posicion == hi1:
        return "Residuo hidrofóbico después de Y1"

    if posicion == y2:
        return "Tirosina Y2"

    if posicion == hi2:
        return "Residuo hidrofóbico después de Y2"

    if y1 < posicion < y2:
        return "Región intermedia"

    if posicion < y1:
        return "Antes de Y1"

    if posicion > y2:
        return "Después de Y2"

    return "No clasificado"


with open(entrada, newline="") as f:
    lector = csv.DictReader(f, delimiter="\t")

    campos = lector.fieldnames + [
        "Motivo_YxxL_I",
        "Y1",
        "Hidrofobico_1",
        "Y2",
        "Hidrofobico_2",
        "Posicion_en_motivo",
    ]

    with open(salida, "w", newline="") as out:
        escritor = csv.DictWriter(
            out,
            fieldnames=campos,
            delimiter="\t"
        )

        escritor.writeheader()

        for fila in lector:

            secuencia = fila["Secuencia_ITAM"]
            posicion = int(fila["Posicion_relativa_ITAM"])

            motivos = encontrar_motivo_itam(secuencia)

            fila["Motivo_YxxL_I"] = ",".join(
                str(x) for x in motivos
            )

            # Buscamos dos motivos YxxL/I
            if len(motivos) >= 2:

                y1 = motivos[0]
                h1 = y1 + 3

                y2 = motivos[1]
                h2 = y2 + 3

                fila["Y1"] = y1
                fila["Hidrofobico_1"] = h1
                fila["Y2"] = y2
                fila["Hidrofobico_2"] = h2

                fila["Posicion_en_motivo"] = clasificar_posicion(
                    posicion,
                    y1,
                    h1,
                    y2,
                    h2
                )

            else:
                fila["Y1"] = ""
                fila["Hidrofobico_1"] = ""
                fila["Y2"] = ""
                fila["Hidrofobico_2"] = ""
                fila["Posicion_en_motivo"] = "No se identificaron dos motivos YxxL/I"

            escritor.writerow(fila)

print(f"Archivo generado: {salida}")
