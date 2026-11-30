import csv

entrada = "datos/VUS_missense_posiciones_GRCh38_CD3.txt"
salida = "resultados/VUS_missense_anotadas_regiones_GRCh38_CD3.txt"

regiones = {
    "CD3D": {
        "señal": (1, 21),
        "extracelular": (22, 105),
        "transmembrana": (106, 126),
        "citoplasmática": (127, 171),
        "ITAM": [(138, 166)]
    },
    "CD3E": {
        "señal": (1, 22),
        "extracelular": (23, 126),
        "transmembrana": (127, 152),
        "citoplasmática": (153, 207),
        "ITAM": [(178, 205)]
    },
    "CD3G": {
        "señal": (1, 22),
        "extracelular": (23, 116),
        "transmembrana": (117, 137),
        "citoplasmática": (138, 182),
        "ITAM": [(149, 177)]
    },
    "CD247": {
        "señal": (1, 21),
        "extracelular": (22, 30),
        "transmembrana": (31, 51),
        "citoplasmática": (52, 164),
        "ITAM": [(61, 89), (100, 128), (131, 159)]
    }
}

def dentro(pos, rango):
    return rango[0] <= pos <= rango[1]

def anotar_region(gene, pos):
    r = regiones[gene]

    if dentro(pos, r["señal"]):
        topologia = "Péptido señal"
    elif dentro(pos, r["extracelular"]):
        topologia = "Extracelular"
    elif dentro(pos, r["transmembrana"]):
        topologia = "Transmembrana"
    elif dentro(pos, r["citoplasmática"]):
        topologia = "Citoplasmática"
    else:
        topologia = "No anotada"

    itams = []
    for i, intervalo in enumerate(r["ITAM"], start=1):
        if dentro(pos, intervalo):
            itams.append(f"ITAM {i}")

    motivo = "; ".join(itams) if itams else "Ninguno"

    return topologia, motivo

with open(entrada, "r") as f_in, open(salida, "w") as f_out:

    reader = csv.DictReader(f_in, delimiter="\t")

    campos = reader.fieldnames + [
        "Region_topologica",
        "Motivo_ITAM"
    ]

    writer = csv.DictWriter(
        f_out,
        fieldnames=campos,
        delimiter="\t"
    )

    writer.writeheader()

    for row in reader:
        gene = row["GeneSymbol"]
        pos = int(row["Position"])

        topologia, itam = anotar_region(gene, pos)

        row["Region_topologica"] = topologia
        row["Motivo_ITAM"] = itam

        writer.writerow(row)

print("Archivo generado:")
print(salida)
