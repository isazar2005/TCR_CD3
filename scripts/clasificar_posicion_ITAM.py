import csv

entrada = "resultados/VUS_ITAM_conservacion_7especies_GRCh38_CD3.txt"
salida = "resultados/VUS_ITAM_clasificadas_GRCh38_CD3.txt"

motivos = {
    "CD3D": [
        (149, 152, "ITAM 1")
    ],
    "CD3E": [
        (188, 191, "ITAM 1"),
        (199, 202, "ITAM 2")
    ],
    "CD3G": [
        (160, 163, "ITAM 1"),
        (171, 174, "ITAM 2")
    ],
    "CD247": [
        (72, 75, "ITAM 1"),
        (83, 86, "ITAM 1"),
        (111, 114, "ITAM 2"),
        (123, 126, "ITAM 2"),
        (142, 145, "ITAM 3"),
        (153, 156, "ITAM 3")
    ]
}

def clasificar(gene, pos):
    pos = int(pos)

    for y, h, nombre in motivos.get(gene, []):
        if pos == y:
            return nombre, "Tirosina del motivo"
        elif pos == h:
            return nombre, "Residuo hidrofóbico del motivo"
        elif y < pos < h:
            return nombre, "Posición intermedia del motivo"

    return "", "Otra posición dentro del ITAM"

with open(entrada, encoding="utf-8-sig") as f:
    reader = csv.DictReader(f, delimiter="\t")
    filas = []

    for row in reader:
        nombre_itam, categoria = clasificar(
            row["GeneSymbol"],
            row["Position"]
        )

        row["ITAM_motivo"] = nombre_itam
        row["Posicion_motivo"] = categoria
        filas.append(row)

campos = list(filas[0].keys())

with open(salida, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=campos, delimiter="\t")
    writer.writeheader()
    writer.writerows(filas)

print("Variantes clasificadas:", len(filas))
print("Archivo generado:", salida)
