import pandas as pd
import json
import re
import os

archivo = "results/variantes_clinicas/variantes_patogenicas_clasificadas.tsv"

proteinas = {
    "CD3D": "CD3D_P04234.json",
    "CD3E": "CD3E_P07766.json",
    "CD3G": "CD3G_P09693.json",
    "CD247": "CD247_P20963.json"
}

df = pd.read_csv(archivo, sep="\t").fillna("")

def obtener_posicion(nombre):
    coincidencia = re.search(
        r"\(p\.[A-Z][a-z]{2}(\d+)",
        str(nombre)
    )
    return int(coincidencia.group(1)) if coincidencia else None

def cargar_anotaciones(gen):
    ruta = "data/reference/" + proteinas[gen]

    with open(ruta) as f:
        datos = json.load(f)

    features = []

    for feature in datos.get("features", []):
        loc = feature.get("location", {})
        inicio = loc.get("start", {}).get("value")
        final = loc.get("end", {}).get("value")

        if inicio is not None and final is not None:
            features.append({
                "tipo": feature.get("type"),
                "descripcion": feature.get("description", ""),
                "inicio": inicio,
                "final": final
            })

    return features

def clasificar_region(posicion, features):

    if posicion is None:
        return "No asignable directamente", "Sin posición proteica"

    region = "No clasificada"

    for f in features:
        if f["inicio"] <= posicion <= f["final"]:
            if f["tipo"] == "Signal":
                region = "Péptido señal"
                break
            elif f["tipo"] == "Transmembrane":
                region = "Transmembrana"
                break
            elif f["tipo"] == "Topological domain":
                if f["descripcion"] == "Extracellular":
                    region = "Extracelular"
                elif f["descripcion"] == "Cytoplasmic":
                    region = "Citoplasmática"

    dominios = [
        f["descripcion"]
        for f in features
        if f["tipo"] == "Domain"
        and f["inicio"] <= posicion <= f["final"]
    ]

    return region, "; ".join(dominios) if dominios else "Ninguno anotado"

resultados = []

for _, fila in df.iterrows():

    gen = fila["GeneSymbol"]

    features = cargar_anotaciones(gen)
    posicion = obtener_posicion(fila["Name"])

    region, dominio = clasificar_region(posicion, features)

    resultados.append({
        "Gene": gen,
        "VariationID": fila["VariationID"],
        "Variant": fila["Name"],
        "ClinicalSignificance": fila["ClinicalSignificance"],
        "Protein_position": posicion,
        "Functional_region": region,
        "Overlapping_domains": dominio
    })

resultado = pd.DataFrame(resultados)

salida = "results/variantes_clinicas/variantes_anotadas_regiones.tsv"

resultado.to_csv(salida, sep="\t", index=False)

print("\nDISTRIBUCIÓN POR REGIÓN")
print(resultado["Functional_region"].value_counts().to_string())

print("\nDISTRIBUCIÓN POR GEN Y REGIÓN")
print(pd.crosstab(
    resultado["Gene"],
    resultado["Functional_region"]
).to_string())

print("\nVARIANTES EN DOMINIOS FUNCIONALES")
print(resultado[
    resultado["Overlapping_domains"] != "Ninguno anotado"
][["Gene", "Variant", "Protein_position",
   "Functional_region", "Overlapping_domains"]].to_string(index=False))

print("\nArchivo generado:", salida)
print("Variantes procesadas:", len(resultado))
PY
