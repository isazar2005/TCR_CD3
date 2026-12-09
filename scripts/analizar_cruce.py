import csv
from collections import Counter

entrada = "resultados/VUS_missense_conservacion_regiones_GRCh38_CD3.txt"

rows = []

with open(entrada, newline="", encoding="utf-8-sig") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        row = {k: (v or "").strip() for k, v in row.items()}
        rows.append(row)

print("Total de variantes:", len(rows))


# ============================================================
# 1. CONSERVACIÓN × ITAM
# ============================================================

print("\n=== CONSERVACIÓN × ITAM ===")

conteo = Counter()

for r in rows:
    if r["Motivo_ITAM"] == "Ninguno":
        localizacion = "Fuera de ITAM"
    else:
        localizacion = "En ITAM"

    conteo[(r["Conservacion"], localizacion)] += 1

for conservacion in [
    "Conservado en 3 especies",
    "Conservado en 2 especies",
    "No conservado"
]:
    for localizacion in ["En ITAM", "Fuera de ITAM"]:
        print(
            f"{conservacion}\t{localizacion}\t"
            f"{conteo[(conservacion, localizacion)]}"
        )


# ============================================================
# 2. CONSERVACIÓN × ITAM ESPECÍFICO
# ============================================================

print("\n=== CONSERVACIÓN × ITAM ESPECÍFICO ===")

conteo_itam = Counter(
    (r["Conservacion"], r["Motivo_ITAM"])
    for r in rows
)

for conservacion in [
    "Conservado en 3 especies",
    "Conservado en 2 especies",
    "No conservado"
]:
    for itam in ["ITAM 1", "ITAM 2", "ITAM 3", "Ninguno"]:
        print(
            f"{conservacion}\t{itam}\t"
            f"{conteo_itam[(conservacion, itam)]}"
        )


# ============================================================
# 3. ITAM POR GEN
# ============================================================

print("\n=== ITAM POR GEN ===")

conteo_gen = Counter(
    (r["GeneSymbol"], r["Motivo_ITAM"])
    for r in rows
)

for gen in ["CD3D", "CD3E", "CD3G", "CD247"]:
    for itam in ["ITAM 1", "ITAM 2", "ITAM 3"]:
        print(
            f"{gen}\t{itam}\t"
            f"{conteo_gen[(gen, itam)]}"
        )


# ============================================================
# 4. VARIANTES 3/3 CONSERVADAS + ITAM
# ============================================================

print("\n=== 3/3 CONSERVADAS + ITAM ===")

for r in rows:

    if (
        r["Conservacion"] == "Conservado en 3 especies"
        and r["Motivo_ITAM"] != "Ninguno"
    ):

        print(
            r["GeneSymbol"],
            r["VariationID"],
            r["Position"],
            f"p.{r['AA_original']}{r['Position']}{r['AA_nuevo']}",
            r["Conservacion"],
            r["Motivo_ITAM"],
            sep="\t"
        )
