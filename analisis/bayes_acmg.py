"""
Marco bayesiano de ACMG (Tavtigian et al., 2018, Genet Med 20:1054): convierte las
evidencias sobre una variante en una probabilidad de que sea patogénica.

Regla de Bayes, escrita con "odds" (probabilidad / (1 − probabilidad)):

    odds posterior = odds previa × factor de cada evidencia

  - Previa: 10 % (0.10) de que una variante de un gen de enfermedad sea patogénica.
  - Cada evidencia multiplica (patogénica) o divide (benigna) según su fuerza:
      apoyo ×2.08 · moderada ×4.33 · fuerte ×18.7 · muy fuerte ×350
  - Clases de la probabilidad posterior:
      > 0.99 patogénica · 0.90–0.99 probablemente patogénica · 0.10–0.90 VUS
      0.001–0.10 probablemente benigna · < 0.001 benigna
  - Los factores son 350^(puntos/8) (Tavtigian 2020): apoyo = 1 punto, moderada = 2,
    fuerte = 4, muy fuerte = 8; las benignas restan. La clase se decide con la suma
    de puntos (≥ 10, 6–9, 0–5, −1 a −6, ≤ −7), que da los mismos cortes que la
    probabilidad pero sin problemas de redondeo en los bordes (6 puntos = 0.89996).

Evidencias que se usan (todas calculadas por la herramienta; la clasificación de
ClinVar NO se usa, así que el resultado se puede comparar a ciegas con ClinVar):
  PVS1           nonsense, frameshift o splicing ±1/±2 (pérdida de función)    ×350
                 Si el stop prematuro escapa del NMD (último exón o últimos 50 nt del
                 penúltimo; variantes_conocidas.predecir_nmd) se fabrica una proteína
                 corta y PVS1 baja (árbol de ClinGen, Abou Tayoun et al., 2018):
                   fuerte (×18.7) si se pierde > 10 % de la proteína o parte de un ITAM
                   moderada (×4.33) si no
  PVS1_moderada  pérdida del codón de inicio                                   ×4.33
  PM1            missense en el núcleo del ITAM (Y o L/I del YxxL/I)           ×4.33
  PM4            inserción/deleción sin corrimiento o pérdida del stop         ×4.33
  PP3 / BP4      Random Forest (modelo_patogenicidad.py), con la fuerza que se
                 MIDIÓ en la validación cruzada (datos/modelo/calibracion_rf.csv)
  PM2_apoyo      la variante no está en gnomAD (ClinGen 2020: apoyo), solo en la región
                 codificante y de splicing (cobertura de exoma); o está pero es muy
                 rara (en ningún grupo continental pasa de 0.05 %, FRECUENCIA_RARA) y
                 cambia la proteína o el splicing. A una sinónima rara pero presente
                 no se le da: se espera que sea silenciosa (BP7)                 ×2.08
  BP7            sinónima o intrónica profunda (fuera de la región de splicing) ÷2.08
  BA1            frecuencia > 5 % en algún grupo continental de gnomAD (o en la de
                 VEP): benigna sin más cálculo

No se usan (decisiones del 6 de diciembre): la conservación de 7 especies (en ACMG
es parte de PP3 y no se puede calibrar: solo existe para CD3) ni la región de
splicing +3..+6 / −3 (haría falta un predictor como SpliceAI).
Simplificación: en el splicing ±1/±2 PVS1 se da completo; la guía de ClinGen lo
gradúa según el exón que se salte (si mantiene el marco de lectura, etc.).
"""

import math
from pathlib import Path

import pandas as pd

import variantes_conocidas

CALIBRACION = Path("datos/modelo/calibracion_rf.csv")   # la genera modelo_patogenicidad.py

PREVIA = 0.10
FACTOR = {"apoyo": 2.08, "moderada": 4.33, "fuerte": 18.7, "muy_fuerte": 350}
# Clase según la suma de puntos (Tavtigian 2020): (mínimo de puntos, clase)
CORTES_PUNTOS = [(10, "Patogénica"), (6, "Probablemente patogénica"), (0, "VUS"),
                 (-6, "Probablemente benigna")]
FACTOR_POR_PUNTO = 350 ** (1 / 8)   # 2.08: un punto de evidencia

TRUNCANTES = {"nonsense", "frameshift", "splicing"}
FRACCION_CRITICA = 0.10   # ClinGen: perder > 10 % de la proteína → PVS1 fuerte
CAMBIO_DE_LONGITUD = {"inframe_indel", "perdida_stop"}
SIN_EFECTO_PREVISTO = {"sinonima", "intronica"}
# PM2 (ausente de gnomAD) solo donde los exomas leen: región codificante y bordes de
# splicing. En intrones profundos y UTR casi no hay cobertura (la mayor parte de gnomAD
# son exomas), así que "no está" no quiere decir "es rara".
# PM2 "muy rara": frecuencia máxima creíble de un alelo patogénico (Whiffin et al., 2017).
# Las deficiencias de CD3 son recesivas y rarísimas (prevalencia ≤ 1 en 1 000 000), así
# que q ≈ √(1/1 000 000) = 0.001; si un solo alelo pudiera explicar hasta la mitad de
# los casos (efecto fundador), el máximo es 0.0005 = 0.05 %. Más frecuente que eso en
# algún grupo de gnomAD → no es lo bastante rara para causar una de estas enfermedades.
FRECUENCIA_RARA = 0.0005
CON_COBERTURA_DE_EXOMA = {"missense", "nonsense", "frameshift", "inframe_indel", "perdida_inicio",
                          "perdida_stop", "sinonima", "splicing", "region_splicing"}


def fuerza_por_lr(lr):
    """
    Fuerza de ACMG que alcanza un likelihood ratio medido. Ej.: 6.3 → moderada
    patogénica (≥ 4.33); 0.19 → moderada benigna (≤ 1/4.33). Se usa el factor
    de la categoría, no el LR exacto (como en Tavtigian 2018 y Pejaver 2022).
    Devuelve (sentido, fuerza) o ("", "") si no alcanza ni apoyo.
    """
    for fuerza in ["fuerte", "moderada", "apoyo"]:   # PP3/BP4 llegan como mucho a fuerte
        if lr >= FACTOR[fuerza]:
            return "patogenica", fuerza
        if lr <= 1 / FACTOR[fuerza]:
            return "benigna", fuerza
    return "", ""


def leer_calibracion():
    """Tramos de prob_rf con su evidencia (PP3_fuerte, BP4_apoyo...). None si falta el archivo."""
    if not CALIBRACION.exists():
        return None
    return pd.read_csv(CALIBRACION, keep_default_na=False)


def evidencia_random_forest(prob_rf, calibracion):
    """('PP3_fuerte', 18.7), ('BP4_moderada', 1/4.33) o None según el tramo de prob_rf."""
    if calibracion is None or pd.isna(prob_rf):
        return None
    tramo = calibracion[(calibracion["desde"] <= prob_rf) & (prob_rf < calibracion["hasta"])]
    if tramo.empty:
        tramo = calibracion.tail(1)   # prob_rf = 1.0
    codigo = tramo["evidencia"].iloc[0]
    if not codigo:
        return None
    fuerza = codigo.split("_", 1)[1]
    factor = FACTOR[fuerza] if codigo.startswith("PP3") else 1 / FACTOR[fuerza]
    return codigo, factor


_proteinas = None


def leer_proteinas():
    """{gen: (largo de la proteína, [(inicio, fin) de cada ITAM])}."""
    global _proteinas
    if _proteinas is None:
        regiones = pd.read_csv(variantes_conocidas.REGIONES)
        secuencias, _origen = variantes_conocidas.leer_secuencias(regiones)
        itam = regiones[regiones["descripcion"] == "ITAM"]
        _proteinas = {gen: (len(secuencia), list(zip(itam.loc[itam["gen"] == gen, "inicio"],
                                                     itam.loc[itam["gen"] == gen, "fin"])))
                      for gen, secuencia in secuencias.items()}
    return _proteinas


def evidencia_pvs1(fila):
    """
    (código, factor, explicación) de PVS1 para una variante truncante.
    Si el ARN se degrada (o no se sabe), PVS1 completo. Si escapa del NMD, la proteína
    se fabrica sin su final: fuerte si pierde > 10 % o parte de un ITAM, si no moderada.
    """
    if fila.get("consecuencia") not in ("nonsense", "frameshift") or fila.get("nmd") != "escapa":
        return "PVS1", FACTOR["muy_fuerte"]
    posicion = fila.get("posicion_proteina")
    proteina = leer_proteinas().get(fila.get("gen") or fila.get("GeneSymbol"))
    if proteina is None or pd.isna(posicion):
        return "PVS1_fuerte", FACTOR["fuerte"]   # escapa, pero no se sabe cuánto pierde
    largo, itams = proteina
    perdida = (largo - int(posicion) + 1) / largo
    pierde_itam = any(fin >= int(posicion) for _inicio, fin in itams)
    if perdida > FRACCION_CRITICA or pierde_itam:
        return "PVS1_fuerte", FACTOR["fuerte"]
    return "PVS1_moderada", FACTOR["moderada"]


def es_rara(fila):
    """
    True si la variante no está en gnomAD, o si está pero en ningún grupo continental
    pasa de FRECUENCIA_RARA (salvo las sinónimas). False si es más frecuente o si no
    hay datos de gnomAD.
    Con este cambio (6 de diciembre), sobre las 930 de ClinVar: 246 variantes más
    reciben PM2, pero solo cambia la clase de 22: 21 VUS de ClinVar y 1 sin clasificar
    pasan de probablemente benignas a VUS (PM2 +1 compensa BP4 −1). Las benignas y las
    patogénicas no cambian de clase y ninguna pasa a probablemente patogénica.
    """
    en_gnomad = fila.get("en_gnomad")
    if en_gnomad is None or pd.isna(en_gnomad):
        return False                      # no se sabe: no se aplica PM2
    if not en_gnomad:
        return True                       # no está en gnomAD
    if fila.get("consecuencia") == "sinonima":
        return False                      # presente y silenciosa: no se sube con PM2
    frecuencia = fila.get("af_max_poblacion")
    return frecuencia is not None and pd.notna(frecuencia) and frecuencia < FRECUENCIA_RARA


def evidencias(fila, calibracion):
    """Lista de (código, factor) de una variante (fila con consecuencia, nucleo_ITAM, prob_rf...)."""
    consecuencia = fila.get("consecuencia")
    lista = []
    # PM2: ausente de gnomAD o muy rara. Solo si se sabe (en_gnomad vacío = sin datos)
    # y si la posición tiene cobertura de exoma
    if es_rara(fila) and consecuencia in CON_COBERTURA_DE_EXOMA:
        lista.append(("PM2_apoyo", FACTOR["apoyo"]))
    if consecuencia in TRUNCANTES:
        lista.append(evidencia_pvs1(fila))
    elif consecuencia == "perdida_inicio":
        lista.append(("PVS1_moderada", FACTOR["moderada"]))
    elif consecuencia in CAMBIO_DE_LONGITUD:
        lista.append(("PM4", FACTOR["moderada"]))
    elif consecuencia in SIN_EFECTO_PREVISTO:
        lista.append(("BP7", 1 / FACTOR["apoyo"]))
    elif consecuencia == "missense":
        if fila.get("nucleo_ITAM"):
            lista.append(("PM1", FACTOR["moderada"]))
        random_forest = evidencia_random_forest(fila.get("prob_rf"), calibracion)
        if random_forest:
            lista.append(random_forest)
    return lista


def probabilidad_posterior(lista):
    """Regla de Bayes con odds: odds previa × factores → probabilidad."""
    odds = PREVIA / (1 - PREVIA)
    for _codigo, factor in lista:
        odds *= factor
    return odds / (1 + odds)


def puntos(lista):
    """Suma de puntos: cada factor es 2.08^puntos (×4.33 = 2 puntos, ÷2.08 = −1 punto)."""
    return round(sum(math.log(factor) / math.log(FACTOR_POR_PUNTO) for _codigo, factor in lista))


def clase(total_puntos):
    for minimo, nombre in CORTES_PUNTOS:
        if total_puntos >= minimo:
            return nombre
    return "Benigna"


def texto_factor(factor):
    return f"×{factor:g}" if factor >= 1 else f"÷{1 / factor:g}"


def anotar(tabla):
    """
    Agrega evidencia_acmg (texto), prob_posterior y clase_acmg. Las variantes sin
    consecuencia (sin anotar) quedan vacías. BA1 (gnomAD > 5 %) gana a todo.
    """
    calibracion = leer_calibracion()
    textos, probabilidades, clases = [], [], []
    for _, fila in tabla.iterrows():
        if pd.isna(fila.get("consecuencia")) or fila.get("consecuencia") in ("", None):
            textos.append(""), probabilidades.append(pd.NA), clases.append("")
            continue
        # La frecuencia más alta que se conozca: la de un grupo de gnomAD (poblaciones.py)
        # o la que trae VEP
        conocidas = [f for f in (fila.get("af_max_poblacion"), fila.get("frecuencia_gnomad"))
                     if f is not None and pd.notna(f)]
        frecuencia = max(conocidas) if conocidas else None
        if frecuencia is not None and frecuencia > 0.05:
            textos.append(f"BA1 (gnomAD {frecuencia:.1%})"), probabilidades.append(0.0)
            clases.append("Benigna")
            continue
        lista = evidencias(fila, calibracion)
        probabilidad = probabilidad_posterior(lista)
        textos.append(" · ".join(f"{codigo} ({texto_factor(factor)})" for codigo, factor in lista)
                      or "sin evidencia (queda la previa)")
        probabilidades.append(round(probabilidad, 4))
        clases.append(clase(puntos(lista)))
    tabla["evidencia_acmg"] = textos
    tabla["prob_posterior"] = probabilidades
    tabla["clase_acmg"] = clases
    return tabla
