import csv

archivo_base = "datos/VUS_missense_posiciones_GRCh38_CD3.txt"
archivo_blosum = "resultados/VUS_missense_BLOSUM62_GRCh38_CD3.txt"
archivo_grantham = "resultados/VUS_missense_Grantham_GRCh38_CD3.txt"
archivo_conservacion = "resultados/VUS_missense_conservacion_7especies_GRCh38_CD3.txt"
archivo_region = "resultados/VUS_missense_anotadas_regiones_GRCh38_CD3.txt"

salida = "resultados/VUS_missense_analisis_integrado_GRCh38_CD3.txt"

def leer_tabla(ruta):
    with open(ruta, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

base = leer_tabla(archivo_base)
blosum = leer_tabla(archivo_blosum)
grantham = leer_tabla(archivo_grantham)
conservacion = leer_tabla(archivo_conservacion)
region = leer_tabla(archivo_region)

def clave(row):
    return (row["GeneSymbol"], row["VariationID"])

blosum_dict = {clave(r): r for r in blosum}
grantham_dict = {clave(r): r for r in grantham}
conservacion_dict = {clave(r): r for r in conservacion}
region_dict = {clave(r): r for r in region}

campos = [
    "GeneSymbol",
    "VariationID",
    "Transcript",
    "cDNA",
    "Position",
    "AA_original",
    "AA_nuevo",
    "Region_topologica",
    "Motivo_ITAM",
    "AA_7_especies",
    "N_coincidencias_humano",
    "N_gaps",
    "Conservacion_7_especies",
    "BLOSUM62",
    "Grantham"
]

filas = []

for r in base:
    k = clave(r)

    if k not in blosum_dict:
        continue
    if k not in grantham_dict:
        continue
    if k not in conservacion_dict:
        continue
    if k not in region_dict:
        continue

    c = conservacion_dict[k]
    reg = region_dict[k]
    b = blosum_dict[k]
    g = grantham_dict[k]

    filas.append({
        "GeneSymbol": r["GeneSymbol"],
        "VariationID": r["VariationID"],
        "Transcript": r["Transcript"],
        "cDNA": r["cDNA"],
        "Position": r["Position"],
        "AA_original": r["AA_original"],
        "AA_nuevo": r["AA_nuevo"],
        "Region_topologica": reg["Region_topologica"],
        "Motivo_ITAM": reg["Motivo_ITAM"],
        "AA_7_especies": c["AA_7_especies"],
        "N_coincidencias_humano": c["N_coincidencias_humano"],
        "N_gaps": c["N_gaps"],
        "Conservacion_7_especies": c["Conservacion_7_especies"],
        "BLOSUM62": b["BLOSUM62"],
        "Grantham": g["Grantham"]
    })

with open(salida, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=campos, delimiter="\t")
    writer.writeheader()
    writer.writerows(filas)

print("Variantes integradas:", len(filas))
print("Archivo generado:", salida)
