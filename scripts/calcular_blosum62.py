import csv
from Bio.Align import substitution_matrices

entrada = "datos/VUS_missense_posiciones_GRCh38_CD3.txt"
salida = "resultados/VUS_missense_BLOSUM62_GRCh38_CD3.txt"

# Cargar matriz BLOSUM62
blosum62 = substitution_matrices.load("BLOSUM62")

# Código de tres letras -> código de una letra
aa = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V"
}

with open(entrada, newline="", encoding="utf-8-sig") as f:
    reader = csv.DictReader(f, delimiter="\t")

    rows = []

    for row in reader:
        original = row["AA_original"].strip()
        nuevo = row["AA_nuevo"].strip()

        score = blosum62[aa[original], aa[nuevo]]

        row["BLOSUM62"] = str(int(score))
        rows.append(row)

campos = list(rows[0].keys())

with open(salida, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=campos,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)

print("Variantes analizadas:", len(rows))
print("Archivo generado:", salida)
