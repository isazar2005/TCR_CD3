import json
import os
import pandas as pd

carpeta = "data/reference"

proteinas = {
    "CD3D": "CD3D_P04234.json",
    "CD3E": "CD3E_P07766.json",
    "CD3G": "CD3G_P09693.json",
    "CD247": "CD247_P20963.json"
}

tipos = [
    "Signal",
    "Chain",
    "Topological domain",
    "Transmembrane",
    "Domain",
    "Modified residue",
    "Glycosylation",
    "Disulfide bond"
]

resultados = []

for gen, archivo in proteinas.items():

    ruta = os.path.join(carpeta, archivo)

    with open(ruta) as f:
        datos = json.load(f)

    longitud = datos["sequence"]["length"]

    print(f"\n===== {gen} =====")
    print("Longitud:", longitud, "aa")

    for feature in datos.get("features", []):

        tipo = feature.get("type")

        if tipo not in tipos:
            continue

        ubicacion = feature.get("location", {})

        inicio = ubicacion.get("start", {}).get("value")
        final = ubicacion.get("end", {}).get("value")

        descripcion = feature.get("description", "")

        if inicio is None or final is None:
            continue

        resultados.append({
            "Gen": gen,
            "Proteina": datos["primaryAccession"],
            "Longitud_aa": longitud,
            "Caracteristica": tipo,
            "Descripcion": descripcion,
            "Inicio": inicio,
            "Final": final,
            "Longitud_region": final - inicio + 1
        })

        print(
            tipo, "|",
            descripcion, "|",
            f"{inicio}-{final}"
        )

df = pd.DataFrame(resultados)

salida = "results/anotaciones_funcionales.tsv"

os.makedirs("results", exist_ok=True)

df.to_csv(salida, sep="\t", index=False)

print("\nArchivo generado:", salida)
print("Total de anotaciones:", len(df))


