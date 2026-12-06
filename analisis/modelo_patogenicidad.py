"""
Random Forest de patogenicidad para variantes missense.

Idea: en los 4 genes CD3 hay muy pocas missense clasificadas (3 patogénicas y 10
benignas), así que el modelo se entrena con las missense de TODO ClinVar (miles
de genes) y después se aplica a las de CD3. Los genes CD3 se dejan fuera del
entrenamiento, para que el modelo no los haya visto.

Características: solo las del cambio de aminoácido (BLOSUM62, Grantham,
hidrofobicidad, volumen, carga, prolina, glicina, cisteína, aromáticos). Ojo:
como solo dependen del par (aminoácido original, aminoácido nuevo), el modelo
termina dando un valor para cada uno de los 380 cambios posibles (20 × 19):
es una "matriz de sustitución aprendida de ClinVar". No sabe nada de la
posición, la región ni la conservación (eso lo ponen las reglas del reporte).

Validación: GroupKFold por gen (se entrena con unos genes y se evalúa con
otros) y ROC-AUC, comparando con medidas simples: Grantham solo, BLOSUM62
solo y la proporción de patogénicas de cada cambio en el entrenamiento.

Genera:
  datos/modelo/probabilidad_por_cambio.csv   probabilidad para los 380 cambios
  datos/modelo/registro_modelo.txt           datos, validación e importancia de cada característica
  datos/modelo/arbol_ejemplo.png             las primeras preguntas de uno de los 300 árboles

Uso (desde la carpeta principal; necesita datos/clinvar/variant_summary.txt.gz):
  python analisis/modelo_patogenicidad.py
Después correr python analisis/variantes_conocidas.py para agregar la columna prob_rf.
"""

import datetime
import re
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import sklearn
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.tree import plot_tree

matplotlib.use("Agg")   # dibujar en un archivo, sin abrir ventanas
import matplotlib.pyplot as plt  # noqa: E402

import variantes_conocidas as vc

CARPETA = Path("datos/modelo")
SALIDA = CARPETA / "probabilidad_por_cambio.csv"
REGISTRO = CARPETA / "registro_modelo.txt"
DIBUJO = CARPETA / "arbol_ejemplo.png"
SEMILLA = 0             # para que el resultado sea el mismo cada vez
NUMERO_DE_GRUPOS = 5    # validación cruzada: 5 grupos de genes

# Solo clasificaciones con al menos una estrella (con criterios)
SIN_ESTRELLAS = {"no assertion criteria provided", "no classification provided",
                 "no classification for the individual variant"}
PATOGENICAS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BENIGNAS = {"Benign", "Likely benign", "Benign/Likely benign"}

# Missense en el nombre de ClinVar: "NM_000733.4(CD3E):c.563A>G (p.Tyr188Cys)"
PATRON = re.compile(r"\(p\.(?P<aa_ref>[A-Z][a-z]{2})\d+(?P<aa_alt>[A-Z][a-z]{2})\)$")

# ---------------------------------------------------------------------------
# Propiedades de cada aminoácido (código de 1 letra)
# ---------------------------------------------------------------------------
# Hidrofobicidad de Kyte y Doolittle (1982): positivo = hidrofóbico
HIDROFOBICIDAD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
# Carga a pH 7 (la histidina casi siempre está sin carga)
CARGA = {"D": -1, "E": -1, "K": 1, "R": 1}
AROMATICOS = set("FWYH")
AMINOACIDOS = list(HIDROFOBICIDAD)


def caracteristicas(aa_ref, aa_alt):
    """Las características de un cambio de aminoácido (códigos de 1 letra)."""
    volumen_ref = vc.PROPIEDADES_GRANTHAM[aa_ref][2]   # volumen de la tabla de Grantham
    volumen_alt = vc.PROPIEDADES_GRANTHAM[aa_alt][2]
    return {
        "blosum62": vc.BLOSUM62[aa_ref][aa_alt],
        "grantham": vc.distancia_grantham(aa_ref, aa_alt),
        "hidrofobicidad_ref": HIDROFOBICIDAD[aa_ref],
        "hidrofobicidad_alt": HIDROFOBICIDAD[aa_alt],
        "cambio_hidrofobicidad": HIDROFOBICIDAD[aa_alt] - HIDROFOBICIDAD[aa_ref],
        "volumen_ref": volumen_ref,
        "cambio_volumen": volumen_alt - volumen_ref,
        "cambio_carga": CARGA.get(aa_alt, 0) - CARGA.get(aa_ref, 0),
        "prolina": int("P" in (aa_ref, aa_alt)),     # rompe hélices y láminas
        "glicina": int("G" in (aa_ref, aa_alt)),     # la más flexible
        "cisteina": int("C" in (aa_ref, aa_alt)),    # puentes disulfuro
        "aromatico": int((aa_ref in AROMATICOS) != (aa_alt in AROMATICOS)),
    }


def tabla_de_caracteristicas(pares):
    """Una fila por cada par (aa_ref, aa_alt)."""
    return pd.DataFrame([caracteristicas(ref, alt) for ref, alt in pares])


# ---------------------------------------------------------------------------
# 1. Datos de entrenamiento: missense de ClinVar fuera de CD3
# ---------------------------------------------------------------------------
def leer_entrenamiento():
    columnas = ["VariationID", "Type", "Name", "GeneSymbol", "ClinicalSignificance",
                "ReviewStatus", "Assembly"]
    tabla = pd.read_csv(vc.CLINVAR, sep="\t", usecols=columnas, dtype=str)
    tabla = tabla[(tabla["Assembly"] == vc.ENSAMBLAJE)
                  & (tabla["Type"] == "single nucleotide variant")
                  & ~tabla["ReviewStatus"].isin(SIN_ESTRELLAS)
                  & ~tabla["GeneSymbol"].str.contains(";", na=True)     # un solo gen
                  & ~tabla["GeneSymbol"].isin(vc.GENES)]                # sin CD3
    tabla = tabla[tabla["ClinicalSignificance"].isin(PATOGENICAS | BENIGNAS)]

    cambios = tabla["Name"].str.extract(PATRON)
    tabla = pd.concat([tabla, cambios], axis=1).dropna(subset=["aa_ref", "aa_alt"])
    tabla["aa_ref"] = tabla["aa_ref"].map(vc.AA3)
    tabla["aa_alt"] = tabla["aa_alt"].map(vc.AA3)
    tabla = tabla[tabla["aa_ref"].isin(AMINOACIDOS) & tabla["aa_alt"].isin(AMINOACIDOS)
                  & (tabla["aa_ref"] != tabla["aa_alt"])]
    tabla = tabla.drop_duplicates("VariationID").reset_index(drop=True)
    tabla["patogenica"] = tabla["ClinicalSignificance"].isin(PATOGENICAS).astype(int)
    return tabla


def nuevo_modelo():
    # class_weight="balanced": las benignas son más del doble que las patogénicas;
    # así una probabilidad de 0.5 quiere decir "tan parecida a una como a la otra".
    return RandomForestClassifier(n_estimators=300, min_samples_leaf=50,
                                  class_weight="balanced", n_jobs=-1, random_state=SEMILLA)


# ---------------------------------------------------------------------------
# 2. Validación cruzada por gen
# ---------------------------------------------------------------------------
def validar(tabla, X):
    """
    ROC-AUC en cada grupo de genes que el modelo no vio. Se compara con:
      - Grantham solo (más distancia = más patogénica)
      - BLOSUM62 solo (más negativo = más patogénica)
      - proporción: fracción de patogénicas de ese mismo cambio en el entrenamiento
    Si el Random Forest no le gana a "proporción", es que solo está contando.
    """
    resultados = {"Random Forest": [], "Grantham": [], "BLOSUM62": [], "Proporción por cambio": []}
    grupos = GroupKFold(n_splits=NUMERO_DE_GRUPOS)
    for entrenamiento, prueba in grupos.split(X, tabla["patogenica"], groups=tabla["GeneSymbol"]):
        y_entrenamiento = tabla["patogenica"].iloc[entrenamiento]
        y_prueba = tabla["patogenica"].iloc[prueba]

        modelo = nuevo_modelo().fit(X.iloc[entrenamiento], y_entrenamiento)
        resultados["Random Forest"].append(
            roc_auc_score(y_prueba, modelo.predict_proba(X.iloc[prueba])[:, 1]))
        resultados["Grantham"].append(roc_auc_score(y_prueba, X["grantham"].iloc[prueba]))
        resultados["BLOSUM62"].append(roc_auc_score(y_prueba, -X["blosum62"].iloc[prueba]))

        proporcion = tabla.iloc[entrenamiento].groupby(["aa_ref", "aa_alt"])["patogenica"].mean()
        claves = pd.MultiIndex.from_frame(tabla.iloc[prueba][["aa_ref", "aa_alt"]])
        resultados["Proporción por cambio"].append(
            roc_auc_score(y_prueba, proporcion.reindex(claves).fillna(proporcion.mean())))
    return {nombre: (np.mean(aucs), np.std(aucs)) for nombre, aucs in resultados.items()}


# ---------------------------------------------------------------------------
# 3. Dibujo de un árbol (para entender qué aprendió)
# ---------------------------------------------------------------------------
def dibujar_arbol(modelo, nombres, ruta, numero=0, niveles=3):
    """
    Dibuja las primeras 'niveles' preguntas del árbol 'numero' del bosque.
    En cada caja: la pregunta, cuántas variantes llegan ahí (% del total) y qué
    fracción es benigna / patogénica (con el peso de class_weight="balanced").
    Naranja = la mayoría es benigna; azul = la mayoría es patogénica.
    Si la respuesta a la pregunta es "sí" se sigue por la izquierda; si es "no", por la derecha.
    """
    arbol = modelo.estimators_[numero]
    figura, ejes = plt.subplots(figsize=(34, 10))
    cajas = plot_tree(arbol, max_depth=niveles, feature_names=nombres,
                      class_names=["benigna", "patogénica"], filled=True, proportion=True,
                      impurity=False, rounded=True, precision=2, fontsize=11, ax=ejes)
    # scikit-learn escribe las cajas en inglés: se traducen y se acortan
    # ("value = [0.11, 0.89]" → "B 0.11 · P 0.89")
    for caja in cajas:
        texto = re.sub(r"value = \[([\d.]+), ([\d.]+)\]", r"B \1 · P \2", caja.get_text())
        caja.set_text(texto.replace("samples", "variantes").replace("class", "mayoría")
                      .replace("True", "sí").replace("False", "no"))
    ejes.set_title(f"Árbol {numero + 1} de {len(modelo.estimators_)}: primeras {niveles} preguntas "
                   f"(el árbol completo tiene {arbol.get_depth()} niveles y {arbol.get_n_leaves()} hojas)\n"
                   "B / P = fracción de benignas / patogénicas que llegan a la caja · "
                   "si la respuesta es «sí», se sigue a la izquierda", fontsize=14)
    figura.savefig(ruta, dpi=120, bbox_inches="tight")
    plt.close(figura)
    return arbol.get_depth(), arbol.get_n_leaves()


# ---------------------------------------------------------------------------
# Programa principal
# ---------------------------------------------------------------------------
def main():
    if not vc.CLINVAR.exists():
        raise SystemExit(f"No se encontró {vc.CLINVAR}.")

    print("Leyendo ClinVar (missense con ≥ 1 estrella, sin genes CD3)...")
    tabla = leer_entrenamiento()
    n_patogenicas = int(tabla["patogenica"].sum())
    n_benignas = len(tabla) - n_patogenicas
    n_genes = tabla["GeneSymbol"].nunique()
    print(f"  {len(tabla)} missense: {n_patogenicas} patogénicas y {n_benignas} benignas, "
          f"en {n_genes} genes")

    # Las características solo dependen del par: se calculan una vez por par
    pares = [(ref, alt) for ref in AMINOACIDOS for alt in AMINOACIDOS if ref != alt]
    por_par = tabla_de_caracteristicas(pares)
    por_par.index = pd.MultiIndex.from_tuples(pares, names=["aa_ref", "aa_alt"])
    X = por_par.loc[list(zip(tabla["aa_ref"], tabla["aa_alt"]))].reset_index(drop=True)

    print(f"Validación cruzada por gen ({NUMERO_DE_GRUPOS} grupos)...")
    validacion = validar(tabla, X)
    for nombre, (media, desviacion) in validacion.items():
        print(f"  ROC-AUC {nombre:<22} {media:.3f} ± {desviacion:.3f}")

    # Modelo final con todos los datos, aplicado a los 380 cambios posibles
    modelo = nuevo_modelo().fit(X, tabla["patogenica"])
    salida = por_par.reset_index()
    salida["prob_rf"] = modelo.predict_proba(por_par)[:, 1].round(3)
    conteo = tabla.groupby(["aa_ref", "aa_alt"])["patogenica"].agg(["sum", "count"])
    salida = salida.merge(conteo, left_on=["aa_ref", "aa_alt"], right_index=True, how="left")
    salida = salida.rename(columns={"sum": "n_patogenicas", "count": "n_total"})
    salida[["n_patogenicas", "n_total"]] = salida[["n_patogenicas", "n_total"]].fillna(0).astype(int)
    CARPETA.mkdir(parents=True, exist_ok=True)
    salida.to_csv(SALIDA, index=False)

    importancia = pd.Series(modelo.feature_importances_, index=X.columns).sort_values(ascending=False)
    print("\nImportancia de cada característica:")
    print(importancia.round(3).to_string())

    fecha_clinvar = datetime.date.fromtimestamp(vc.CLINVAR.stat().st_mtime)
    REGISTRO.write_text("\n".join([
        f"Fecha: {datetime.date.today()}",
        f"ClinVar: {vc.CLINVAR} (descargado el {fecha_clinvar}), {vc.ENSAMBLAJE}",
        "Entrenamiento: missense (una base) con ≥ 1 estrella, patogénica/probablemente patogénica "
        "contra benigna/probablemente benigna, sin CD3D, CD3E, CD3G ni CD247",
        f"  {len(tabla)} variantes: {n_patogenicas} patogénicas, {n_benignas} benignas, {n_genes} genes",
        f"Modelo: scikit-learn {sklearn.__version__}, {modelo}",
        f"Validación: GroupKFold por gen, {NUMERO_DE_GRUPOS} grupos (ROC-AUC media ± desviación)",
        *[f"  {nombre:<22} {media:.3f} ± {desviacion:.3f}" for nombre, (media, desviacion) in validacion.items()],
        "Importancia de cada característica:",
        *[f"  {nombre:<22} {valor:.3f}" for nombre, valor in importancia.items()],
        "",
    ]), encoding="utf-8")
    profundidad, hojas = dibujar_arbol(modelo, list(X.columns), DIBUJO)
    print(f"\nGuardado: {SALIDA} ({len(salida)} cambios)")
    print(f"Guardado: {DIBUJO} (árbol 1: {profundidad} niveles, {hojas} hojas)")
    print(f"Guardado: {REGISTRO}")


if __name__ == "__main__":
    main()
