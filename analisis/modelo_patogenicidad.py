"""
Random Forest de patogenicidad para variantes missense.

Idea: en los 4 genes CD3 hay muy pocas missense clasificadas (3 patogénicas y 10
benignas), así que el modelo se entrena con las missense de TODO ClinVar (miles
de genes) y después se aplica a las de CD3. Los genes CD3 se dejan fuera del
entrenamiento, para que el modelo no los haya visto.

Características (18):
  - del cambio de aminoácido (fase 1): BLOSUM62, Grantham, hidrofobicidad,
    volumen, carga, prolina, glicina, cisteína, aromáticos;
  - de la posición en la proteína (fase 1b), del proteoma humano revisado de
    UniProt: posición relativa, péptido señal, transmembrana, dominio, sitio
    modificado (fosforilación, glicosilación) y cisteína de un puente disulfuro.
Para usar la posición, el aminoácido de ClinVar tiene que ser el mismo que el de
UniProt en esa posición (si no, ClinVar numera sobre otra isoforma y se descarta).
Sigue sin conservación entre especies: la de conservacion.py solo existe para CD3.

Validación: GroupKFold por gen (se entrena con unos genes y se evalúa con otros)
y ROC-AUC. Se compara con el modelo de la fase 1 (solo el cambio), con la
proporción de patogénicas de cada cambio, con Grantham solo y con BLOSUM62 solo.

Pasos (desde la carpeta principal):
  python analisis/modelo_patogenicidad.py descargar   # proteoma humano de UniProt (~15 MB, necesita internet)
  python analisis/modelo_patogenicidad.py entrenar    # necesita ClinVar; tarda unos minutos
Después correr python analisis/variantes_conocidas.py para actualizar la columna prob_rf.

Genera:
  datos/uniprot/proteoma_humano.tsv.gz      (descargar; no se sube a git)
  datos/uniprot/registro_descarga.txt       fecha, versión de UniProt y número de proteínas
  datos/modelo/probabilidad_cd3.csv         probabilidad de todas las missense posibles de las 4 proteínas
  datos/modelo/calibracion_rf.csv           likelihood ratio de cada tramo de prob_rf → evidencia de ACMG (bayes_acmg.py)
  datos/modelo/registro_modelo.txt          datos, validación e importancia de cada característica
  datos/modelo/arbol_ejemplo.png            las primeras preguntas de uno de los 300 árboles
"""

import datetime
import re
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import requests
import sklearn
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.tree import plot_tree

matplotlib.use("Agg")   # dibujar en un archivo, sin abrir ventanas
import matplotlib.pyplot as plt  # noqa: E402

import bayes_acmg  # noqa: E402
import variantes_conocidas as vc  # noqa: E402

CARPETA = Path("datos/modelo")
SALIDA = CARPETA / "probabilidad_cd3.csv"
CALIBRACION = bayes_acmg.CALIBRACION   # datos/modelo/calibracion_rf.csv
REGISTRO = CARPETA / "registro_modelo.txt"
DIBUJO = CARPETA / "arbol_ejemplo.png"
SEMILLA = 0             # para que el resultado sea el mismo cada vez
NUMERO_DE_GRUPOS = 5    # validación cruzada: 5 grupos de genes

# Proteoma humano revisado (Swiss-Prot), isoforma canónica, con sus regiones
PROTEOMA = Path("datos/uniprot/proteoma_humano.tsv.gz")
REGISTRO_PROTEOMA = Path("datos/uniprot/registro_descarga.txt")
URL_PROTEOMA = ("https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv"
                "&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29"
                "&fields=accession,gene_primary,length,sequence,ft_signal,ft_transmem,"
                "ft_domain,ft_region,ft_mod_res,ft_carbohyd,ft_disulfid")   # ft_region no se usa (ver abajo)

# Solo clasificaciones con al menos una estrella (con criterios)
SIN_ESTRELLAS = {"no assertion criteria provided", "no classification provided",
                 "no classification for the individual variant"}
PATOGENICAS = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BENIGNAS = {"Benign", "Likely benign", "Benign/Likely benign"}

# Missense en el nombre de ClinVar: "NM_000733.4(CD3E):c.563A>G (p.Tyr188Cys)"
PATRON = re.compile(r"\(p\.(?P<aa_ref>[A-Z][a-z]{2})(?P<posicion>\d+)(?P<aa_alt>[A-Z][a-z]{2})\)$")

# ---------------------------------------------------------------------------
# 1. Características del cambio de aminoácido (fase 1)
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


CARACTERISTICAS_CAMBIO = list(caracteristicas("A", "R"))


# ---------------------------------------------------------------------------
# 2. Características de la posición (fase 1b): regiones de UniProt
# ---------------------------------------------------------------------------
# Cada rasgo en el TSV de UniProt se ve así:
#   'TRANSMEM 127..152; /note="Helical"; /evidence="ECO:0000255"'
#   'MOD_RES 188; /note="Phosphotyrosine"; ...'
#   'DISULFID 49..98; ...'   (puente entre la cisteína 49 y la 98)
PATRON_RASGO = re.compile(r'\b(SIGNAL|TRANSMEM|DOMAIN|MOD_RES|CARBOHYD|DISULFID) '
                          r'([<>?]?\d*)(?:\.\.([<>?]?\d*))?(?:; /note="([^"]*)")?')
#
# La "región desordenada" de UniProt NO se usa (decidido el 6 de diciembre): es una
# predicción automática (MobiDB-lite) que está en las colas de CD3E y CD247 pero no
# en las de CD3D y CD3G, aunque las 4 son desordenadas. Con ella la misma tirosina
# del ITAM valía 0.81 en CD3D y 0.42 en CD3E. El AUC baja de 0.818 a 0.792.
CARACTERISTICAS_POSICION = ["posicion_relativa", "peptido_senal", "transmembrana", "dominio",
                            "sitio_modificado", "puente_disulfuro"]


def numero(texto):
    """'<1' → 1, '207' → 207, '?' o '' → None (UniProt marca así los extremos inciertos)."""
    digitos = re.sub(r"\D", "", texto or "")
    return int(digitos) if digitos else None


def rasgos(fila):
    """Lista de (tipo, inicio, fin, nota) de una proteína del TSV de UniProt."""
    lista = []
    for columna in ["Signal peptide", "Transmembrane", "Domain [FT]",
                    "Modified residue", "Glycosylation", "Disulfide bond"]:
        for tipo, inicio, fin, nota in PATRON_RASGO.findall(str(fila.get(columna, "") or "")):
            inicio, fin = numero(inicio), numero(fin)
            if inicio is not None:
                lista.append((tipo, inicio, fin if fin is not None else inicio, nota))
    return lista


def mapa_de_posiciones(longitud, lista_rasgos):
    """
    Para cada característica de posición, un arreglo de 0/1 por aminoácido
    (índice 1 = Met1; el índice 0 no se usa).
    """
    mapa = {nombre: np.zeros(longitud + 1, dtype=int) for nombre in CARACTERISTICAS_POSICION[1:]}
    for tipo, inicio, fin, nota in lista_rasgos:
        tramo = slice(inicio, min(fin, longitud) + 1)
        if tipo == "SIGNAL":
            mapa["peptido_senal"][tramo] = 1
        elif tipo == "TRANSMEM":
            mapa["transmembrana"][tramo] = 1
        elif tipo == "DOMAIN":
            mapa["dominio"][tramo] = 1
        elif tipo in ("MOD_RES", "CARBOHYD"):
            mapa["sitio_modificado"][inicio] = 1
        elif tipo == "DISULFID":
            # No es un tramo: son las dos cisteínas del puente
            for extremo in (inicio, fin):
                if extremo <= longitud:
                    mapa["puente_disulfuro"][extremo] = 1
    return mapa


def leer_proteoma():
    """{gen: [(accesión, secuencia, mapa de posiciones), ...]} del proteoma de UniProt."""
    if not PROTEOMA.exists():
        raise SystemExit(f"No se encontró {PROTEOMA}. Primero corre:\n"
                         "  python analisis/modelo_patogenicidad.py descargar")
    tabla = pd.read_csv(PROTEOMA, sep="\t", dtype=str, keep_default_na=False)
    proteoma = {}
    for _, fila in tabla.iterrows():
        if not fila["Gene Names (primary)"]:
            continue
        secuencia = fila["Sequence"]
        mapa = mapa_de_posiciones(len(secuencia), rasgos(fila))
        proteoma.setdefault(fila["Gene Names (primary)"], []).append((fila["Entry"], secuencia, mapa))
    return proteoma


def caracteristicas_posicion(proteoma, gen, posicion, aa_ref):
    """
    Características de posición de una variante, o None si ninguna proteína de
    UniProt de ese gen tiene aa_ref en esa posición (ClinVar usa otra isoforma).
    """
    for _accesion, secuencia, mapa in proteoma.get(gen, []):
        if posicion <= len(secuencia) and secuencia[posicion - 1] == aa_ref:
            fila = {"posicion_relativa": posicion / len(secuencia)}
            fila.update({nombre: int(valores[posicion]) for nombre, valores in mapa.items()})
            return fila
    return None


# ---------------------------------------------------------------------------
# 3. Datos de entrenamiento: missense de ClinVar fuera de CD3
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
    tabla["posicion"] = tabla["posicion"].astype(int)
    tabla = tabla[tabla["aa_ref"].isin(AMINOACIDOS) & tabla["aa_alt"].isin(AMINOACIDOS)
                  & (tabla["aa_ref"] != tabla["aa_alt"])]
    tabla = tabla.drop_duplicates("VariationID").reset_index(drop=True)
    tabla["patogenica"] = tabla["ClinicalSignificance"].isin(PATOGENICAS).astype(int)
    return tabla


def armar_caracteristicas(tabla, proteoma):
    """
    Tabla X con las 18 características. Devuelve (tabla, X) solo con las variantes
    cuya posición se pudo ubicar en UniProt (la misma isoforma).
    """
    posicion = [caracteristicas_posicion(proteoma, gen, pos, ref) for gen, pos, ref
                in zip(tabla["GeneSymbol"], tabla["posicion"], tabla["aa_ref"])]
    ubicadas = [p is not None for p in posicion]
    tabla = tabla[ubicadas].reset_index(drop=True)
    X_posicion = pd.DataFrame([p for p in posicion if p is not None])
    X_cambio = pd.DataFrame([caracteristicas(ref, alt) for ref, alt in zip(tabla["aa_ref"], tabla["aa_alt"])])
    return tabla, pd.concat([X_cambio, X_posicion], axis=1)


def nuevo_modelo():
    # class_weight="balanced": las benignas son más del doble que las patogénicas;
    # así una probabilidad de 0.5 quiere decir "tan parecida a una como a la otra".
    return RandomForestClassifier(n_estimators=300, min_samples_leaf=50,
                                  class_weight="balanced", n_jobs=-1, random_state=SEMILLA)


# ---------------------------------------------------------------------------
# 4. Validación cruzada por gen
# ---------------------------------------------------------------------------
def validar(tabla, X):
    """
    ROC-AUC en cada grupo de genes que el modelo no vio. Se compara:
      - Random Forest con el cambio y la posición (fase 1b, el que se usa)
      - Random Forest solo con el cambio (fase 1)
      - proporción: fracción de patogénicas de ese mismo cambio en el entrenamiento
      - Grantham solo (más distancia = más patogénica) y BLOSUM62 solo (más negativo = más)
    """
    resultados = {"RF cambio + posición": [], "RF solo cambio": [], "Proporción por cambio": [],
                  "Grantham": [], "BLOSUM62": []}
    # Predicción de cada variante hecha por un modelo que NO vio su gen (para calibrar)
    fuera_del_grupo = np.zeros(len(tabla))
    grupos = GroupKFold(n_splits=NUMERO_DE_GRUPOS)
    for entrenamiento, prueba in grupos.split(X, tabla["patogenica"], groups=tabla["GeneSymbol"]):
        y_entrenamiento = tabla["patogenica"].iloc[entrenamiento]
        y_prueba = tabla["patogenica"].iloc[prueba]

        for nombre, columnas in [("RF cambio + posición", list(X.columns)),
                                 ("RF solo cambio", CARACTERISTICAS_CAMBIO)]:
            modelo = nuevo_modelo().fit(X[columnas].iloc[entrenamiento], y_entrenamiento)
            prediccion = modelo.predict_proba(X[columnas].iloc[prueba])[:, 1]
            resultados[nombre].append(roc_auc_score(y_prueba, prediccion))
            if nombre == "RF cambio + posición":
                fuera_del_grupo[prueba] = prediccion

        proporcion = tabla.iloc[entrenamiento].groupby(["aa_ref", "aa_alt"])["patogenica"].mean()
        claves = pd.MultiIndex.from_frame(tabla.iloc[prueba][["aa_ref", "aa_alt"]])
        resultados["Proporción por cambio"].append(
            roc_auc_score(y_prueba, proporcion.reindex(claves).fillna(proporcion.mean())))
        resultados["Grantham"].append(roc_auc_score(y_prueba, X["grantham"].iloc[prueba]))
        resultados["BLOSUM62"].append(roc_auc_score(y_prueba, -X["blosum62"].iloc[prueba]))
    resumen = {nombre: (np.mean(aucs), np.std(aucs)) for nombre, aucs in resultados.items()}
    return resumen, fuera_del_grupo


def calibrar(prediccion, patogenica, ancho=0.1):
    """
    Cuánto vale prob_rf como evidencia de ACMG, medido y no supuesto. Por tramos de
    prob_rf (0–0.1, 0.1–0.2, ...) se calcula el likelihood ratio:
        LR = (fracción de las patogénicas que cae en el tramo) / (fracción de las benignas)
    con predicciones de genes que el modelo no vio. LR 6.3 = en ese tramo una
    patogénica es 6.3 veces más frecuente que una benigna → PP3 moderada (≥ 4.33).
    """
    bordes = np.round(np.arange(0, 1 + ancho / 2, ancho), 2)
    tramo = np.clip(np.digitize(prediccion, bordes) - 1, 0, len(bordes) - 2)
    patogenica = np.asarray(patogenica)
    total_patogenicas, total_benignas = patogenica.sum(), (1 - patogenica).sum()
    filas = []
    for i in range(len(bordes) - 1):
        n_patogenicas = int(((tramo == i) & (patogenica == 1)).sum())
        n_benignas = int(((tramo == i) & (patogenica == 0)).sum())
        lr = (n_patogenicas / total_patogenicas) / (n_benignas / total_benignas) if n_benignas else np.inf
        sentido, fuerza = bayes_acmg.fuerza_por_lr(lr)
        codigo = {"patogenica": f"PP3_{fuerza}", "benigna": f"BP4_{fuerza}"}.get(sentido, "")
        filas.append({"desde": bordes[i], "hasta": bordes[i + 1], "n_patogenicas": n_patogenicas,
                      "n_benignas": n_benignas, "LR": round(lr, 2), "evidencia": codigo})
    return pd.DataFrame(filas)


# ---------------------------------------------------------------------------
# 5. Aplicar a CD3: todas las missense posibles de las 4 proteínas
# ---------------------------------------------------------------------------
def todas_las_missense_cd3(proteoma):
    """Una fila por cada (gen, posición, aminoácido nuevo) posible en CD3D/E/G y CD247."""
    regiones = pd.read_csv(vc.REGIONES)
    secuencias, _origen = vc.leer_secuencias(regiones)
    filas = []
    for gen in vc.GENES:
        entradas = proteoma.get(gen, [])
        if not entradas:
            raise SystemExit(f"{gen} no está en {PROTEOMA}")
        _accesion, secuencia, mapa = entradas[0]
        if secuencia != secuencias.get(gen):
            print(f"Aviso: la secuencia de {gen} en UniProt no es la de datos/referencias/")
        for posicion, aa_ref in enumerate(secuencia, start=1):
            if aa_ref not in AMINOACIDOS:
                continue
            for aa_alt in AMINOACIDOS:
                if aa_alt != aa_ref:
                    filas.append({"gen": gen, "posicion_proteina": posicion,
                                  "aa_ref": aa_ref, "aa_alt": aa_alt})
    tabla = pd.DataFrame(filas)
    X_cambio = pd.DataFrame([caracteristicas(r, a) for r, a in zip(tabla["aa_ref"], tabla["aa_alt"])])
    X_posicion = pd.DataFrame([caracteristicas_posicion(proteoma, g, p, r) for g, p, r
                               in zip(tabla["gen"], tabla["posicion_proteina"], tabla["aa_ref"])])
    return tabla, pd.concat([X_cambio, X_posicion], axis=1)


# ---------------------------------------------------------------------------
# 6. Dibujo de un árbol (para entender qué aprendió)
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
# Pasos
# ---------------------------------------------------------------------------
def descargar():
    """Baja el proteoma humano revisado de UniProt (isoformas canónicas y sus regiones)."""
    PROTEOMA.parent.mkdir(parents=True, exist_ok=True)
    print("Descargando el proteoma humano revisado de UniProt...")
    respuesta = requests.get(URL_PROTEOMA, timeout=600)
    respuesta.raise_for_status()
    PROTEOMA.write_bytes(respuesta.content)
    version = respuesta.headers.get("X-UniProt-Release", "desconocida")
    fecha_version = respuesta.headers.get("X-UniProt-Release-Date", "")
    proteinas = len(pd.read_csv(PROTEOMA, sep="\t", usecols=["Entry"]))
    REGISTRO_PROTEOMA.write_text("\n".join([
        f"Fecha de descarga: {datetime.date.today()}",
        f"UniProt release: {version} ({fecha_version})",
        "Consulta: organism_id:9606 AND reviewed:true (Swiss-Prot, isoforma canónica)",
        f"Proteínas: {proteinas}",
        f"URL: {URL_PROTEOMA}",
        "",
    ]), encoding="utf-8")
    print(f"Guardado: {PROTEOMA} ({proteinas} proteínas, UniProt {version})")
    print(f"Guardado: {REGISTRO_PROTEOMA}")


def entrenar():
    if not vc.CLINVAR.exists():
        raise SystemExit(f"No se encontró {vc.CLINVAR}.")

    print("Leyendo el proteoma de UniProt...")
    proteoma = leer_proteoma()
    print("Leyendo ClinVar (missense con ≥ 1 estrella, sin genes CD3)...")
    tabla = leer_entrenamiento()
    leidas = len(tabla)
    tabla, X = armar_caracteristicas(tabla, proteoma)
    n_patogenicas = int(tabla["patogenica"].sum())
    n_benignas = len(tabla) - n_patogenicas
    n_genes = tabla["GeneSymbol"].nunique()
    print(f"  {leidas} missense; {len(tabla)} ubicadas en la isoforma canónica de UniProt "
          f"({leidas - len(tabla)} descartadas): {n_patogenicas} patogénicas y "
          f"{n_benignas} benignas, en {n_genes} genes")

    print(f"Validación cruzada por gen ({NUMERO_DE_GRUPOS} grupos)...")
    validacion, fuera_del_grupo = validar(tabla, X)
    for nombre, (media, desviacion) in validacion.items():
        print(f"  ROC-AUC {nombre:<22} {media:.3f} ± {desviacion:.3f}")

    calibracion = calibrar(fuera_del_grupo, tabla["patogenica"])
    CARPETA.mkdir(parents=True, exist_ok=True)
    calibracion.to_csv(CALIBRACION, index=False)
    print("\nCalibración para ACMG (likelihood ratio por tramo de prob_rf):")
    print(calibracion.to_string(index=False))

    # Modelo final con todos los datos, aplicado a todas las missense posibles de CD3
    modelo = nuevo_modelo().fit(X, tabla["patogenica"])
    cd3, X_cd3 = todas_las_missense_cd3(proteoma)
    cd3["prob_rf"] = modelo.predict_proba(X_cd3[X.columns])[:, 1].round(3)
    CARPETA.mkdir(parents=True, exist_ok=True)
    cd3.to_csv(SALIDA, index=False)

    importancia = pd.Series(modelo.feature_importances_, index=X.columns).sort_values(ascending=False)
    print("\nImportancia de cada característica:")
    print(importancia.round(3).to_string())
    profundidad, hojas = dibujar_arbol(modelo, list(X.columns), DIBUJO)

    fecha_clinvar = datetime.date.fromtimestamp(vc.CLINVAR.stat().st_mtime)
    version_uniprot = next((linea for linea in REGISTRO_PROTEOMA.read_text(encoding="utf-8").splitlines()
                            if linea.startswith("UniProt")), "UniProt: versión desconocida")
    REGISTRO.write_text("\n".join([
        f"Fecha: {datetime.date.today()}",
        f"ClinVar: {vc.CLINVAR} (descargado el {fecha_clinvar}), {vc.ENSAMBLAJE}",
        f"{version_uniprot}; proteoma humano revisado ({PROTEOMA})",
        "Entrenamiento: missense (una base) con ≥ 1 estrella, patogénica/probablemente patogénica "
        "contra benigna/probablemente benigna, sin CD3D, CD3E, CD3G ni CD247",
        f"  {leidas} variantes leídas; {len(tabla)} ubicadas en la isoforma canónica de UniProt: "
        f"{n_patogenicas} patogénicas, {n_benignas} benignas, {n_genes} genes",
        f"Características ({len(X.columns)}): {', '.join(X.columns)}",
        f"Modelo: scikit-learn {sklearn.__version__}, {modelo}",
        f"Validación: GroupKFold por gen, {NUMERO_DE_GRUPOS} grupos (ROC-AUC media ± desviación)",
        *[f"  {nombre:<22} {media:.3f} ± {desviacion:.3f}" for nombre, (media, desviacion) in validacion.items()],
        "Importancia de cada característica:",
        *[f"  {nombre:<22} {valor:.3f}" for nombre, valor in importancia.items()],
        "",
    ]), encoding="utf-8")
    print(f"\nGuardado: {SALIDA} ({len(cd3)} missense posibles en CD3)")
    print(f"Guardado: {CALIBRACION}")
    print(f"Guardado: {DIBUJO} (árbol 1: {profundidad} niveles, {hojas} hojas)")
    print(f"Guardado: {REGISTRO}")


def main():
    pasos = {"descargar": descargar, "entrenar": entrenar}
    if len(sys.argv) != 2 or sys.argv[1] not in pasos:
        raise SystemExit("Uso: python analisis/modelo_patogenicidad.py descargar|entrenar")
    pasos[sys.argv[1]]()


if __name__ == "__main__":
    main()
