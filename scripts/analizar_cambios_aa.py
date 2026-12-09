import csv

entrada = "resultados/VUS_missense_conservacion_regiones_GRCh38_CD3.txt"
salida = "resultados/VUS_50_conservadas_ITAM.txt"

propiedades = {
    "Ala": ("No polar", "Pequeño"),
    "Val": ("No polar", "Mediano"),
    "Leu": ("No polar", "Mediano"),
    "Ile": ("No polar", "Mediano"),
    "Met": ("No polar", "Mediano"),
    "Pro": ("No polar", "Pequeño"),
    "Gly": ("No polar", "Muy pequeño"),
    "Phe": ("Aromático", "Grande"),
    "Tyr": ("Aromático", "Grande"),
    "Trp": ("Aromático", "Grande"),
    "Ser": ("Polar", "Pequeño"),
    "Thr": ("Polar", "Pequeño"),
    "Asn": ("Polar", "Mediano"),
    "Gln": ("Polar", "Mediano"),
    "Cys": ("Polar", "Pequeño"),
    "Asp": ("Ácido", "Mediano"),
    "Glu": ("Ácido", "Mediano"),
    "Lys": ("Básico", "Mediano"),
    "Arg": ("Básico", "Grande"),
    "His": ("Básico", "Mediano")
}

def clasificar_cambio(original, nuevo):
    prop_orig = propiedades[original]
    prop_nuevo = propiedades[nuevo]

    if prop_orig[0] == prop_nuevo[0]:
        tipo = "Misma clase"
    elif prop_orig[0] in {"Ácido", "Básico"} or prop_nuevo[0] in {"Ácido", "Básico"}:
        tipo = "Cambio de carga/polaridad"
    else:
        tipo = "Cambio de clase fisicoquímica"

    if prop_orig[1] == prop_nuevo[1]:
        tamano = "Tamaño similar"
    else:
        tamano = "Cambio de tamaño"

    return tipo, tamano


with open(entrada, newline="", encoding="utf-8-sig") as f:
    reader = csv.DictReader(f, delimiter="\t")
    rows = []

    for row in reader:
        row = {k: (v or "").strip() for k, v in row.items()}

        if (
            row["Conservacion"] == "Conservado en 3 especies"
            and row["Motivo_ITAM"] != "Ninguno"
        ):
            rows.append(row)


with open(salida, "w", newline="", encoding="utf-8") as f:

    campos = [
        "GeneSymbol",
        "VariationID",
        "Position",
        "AA_original",
        "AA_nuevo",
        "Region_topologica",
        "Motivo_ITAM",
        "Clase_original",
        "Clase_nuevo",
        "Tipo_cambio",
        "Cambio_tamano"
    ]

    writer = csv.DictWriter(
        f,
        fieldnames=campos,
        delimiter="\t"
    )

    writer.writeheader()

    for r in rows:
        original = r["AA_original"]
        nuevo = r["AA_nuevo"]

        clase_orig = propiedades[original][0]
        clase_nuevo = propiedades[nuevo][0]

        tipo, tamano = clasificar_cambio(original, nuevo)

        writer.writerow({
            "GeneSymbol": r["GeneSymbol"],
            "VariationID": r["VariationID"],
            "Position": r["Position"],
            "AA_original": original,
            "AA_nuevo": nuevo,
            "Region_topologica": r["Region_topologica"],
            "Motivo_ITAM": r["Motivo_ITAM"],
            "Clase_original": clase_orig,
            "Clase_nuevo": clase_nuevo,
            "Tipo_cambio": tipo,
            "Cambio_tamano": tamano
        })

print("Variantes analizadas:", len(rows))
print("Archivo generado:", salida)
