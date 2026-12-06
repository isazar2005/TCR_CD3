"""
Frecuencias por población (gnomAD) y riesgo de portadores y de afectados.

Las 4 enfermedades del complejo CD3 son autosómicas recesivas. Si q es la suma de
las frecuencias de los alelos patogénicos de un gen en una población, con
Hardy-Weinberg (apareamiento al azar):
    portadores (una copia)        ≈ 2q      (2pq, con p ≈ 1)
    afectados  (dos copias)       ≈ q²
Si en una población no se vio ningún alelo patogénico, q no es 0: solo se sabe que
es pequeña. Se da un límite superior con la "regla del 3" (IC 95 %): q < 3 / N,
con N = número de alelos secuenciados en esa población.

Alelos patogénicos (decidido el 6 de diciembre): solo los patogénicos o
probablemente patogénicos de ClinVar (grupo "Patogenica" de variantes_conocidas.csv).

Datos: gnomAD v4 (exomas + genomas), por la API pública de gnomAD. Solo se envía el
nombre de cada gen; nada de pacientes.
Ojo: las poblaciones de gnomAD son grupos de ANCESTRÍA GENÉTICA, no nacionalidades.
La más cercana a Colombia es "amr" (latina / americana mezclada).

Pasos (desde la carpeta principal):
  python analisis/poblaciones.py descargar   # gnomAD de los 4 genes (necesita internet)
  python analisis/variantes_conocidas.py     # une las frecuencias (PM2 y BA1 en bayes_acmg)
  python analisis/poblaciones.py riesgo      # tabla de riesgo por gen y población

Genera:
  datos/gnomad/gnomad_cd3.csv               conteos por variante y población (AC = alelos con la variante, AN = alelos secuenciados)
  datos/gnomad/registro_descarga.txt        fecha y versión
  datos/gnomad/riesgo_por_poblacion.csv     q, portadores y afectados por gen y población
"""

import datetime
import sys
import time
from pathlib import Path

import pandas as pd
import requests

CARPETA = Path("datos/gnomad")
GNOMAD = CARPETA / "gnomad_cd3.csv"
REGISTRO = CARPETA / "registro_descarga.txt"
RIESGO = CARPETA / "riesgo_por_poblacion.csv"
VARIANTES_CONOCIDAS = Path("datos/ejemplos/variantes_conocidas.csv")

API = "https://gnomad.broadinstitute.org/api"
CONJUNTO = "gnomad_r4"
GENES = ["CD3D", "CD3E", "CD3G", "CD247"]

POBLACIONES = {
    "amr": "Latina / americana mezclada",
    "afr": "Africana / afroamericana",
    "nfe": "Europea no finlandesa",
    "fin": "Finlandesa",
    "asj": "Judía asquenazí",
    "eas": "Asiática del este",
    "sas": "Asiática del sur",
    "mid": "Medio Oriente",
    "ami": "Amish",
    "remaining": "Otras",
}
# Para la frecuencia máxima por población (BA1), como el "grpmax" de gnomAD v4: solo los
# grupos grandes y sin cuello de botella (sin amish, asquenazí, finlandesa, Medio Oriente, otras)
GRUPOS_CONTINENTALES = ["afr", "amr", "eas", "nfe", "sas"]

CONSULTA = """
{ gene(gene_symbol: "%s", reference_genome: GRCh38) {
    variants(dataset: %s) {
      variant_id
      exome { ac an populations { id ac an } }
      genome { ac an populations { id ac an } }
} } }
"""


# ---------------------------------------------------------------------------
# 1. Descargar
# ---------------------------------------------------------------------------
def leer_respuesta(gen, variantes):
    """
    Una fila por variante: AC y AN totales y de cada población, sumando exomas y
    genomas (son personas distintas en gnomAD v4).
    """
    filas = []
    for variante in variantes:
        fila = {"gen": gen, "variant_id": variante["variant_id"], "ac_total": 0, "an_total": 0}
        for conjunto in ("exome", "genome"):
            datos = variante.get(conjunto)
            if not datos:
                continue
            fila["ac_total"] += datos["ac"]
            fila["an_total"] += datos["an"]
            for poblacion in datos["populations"]:
                if poblacion["id"] in POBLACIONES:   # gnomAD también trae XX / XY: no se usan
                    fila[f"ac_{poblacion['id']}"] = fila.get(f"ac_{poblacion['id']}", 0) + poblacion["ac"]
                    fila[f"an_{poblacion['id']}"] = fila.get(f"an_{poblacion['id']}", 0) + poblacion["an"]
        filas.append(fila)
    return filas


def descargar():
    CARPETA.mkdir(parents=True, exist_ok=True)
    filas = []
    for gen in GENES:
        respuesta = requests.post(API, json={"query": CONSULTA % (gen, CONJUNTO)}, timeout=180)
        respuesta.raise_for_status()
        datos = respuesta.json()
        if "errors" in datos:
            raise SystemExit(f"gnomAD respondió con un error para {gen}: {datos['errors']}")
        variantes = datos["data"]["gene"]["variants"]
        filas += leer_respuesta(gen, variantes)
        print(f"{gen}: {len(variantes)} variantes en gnomAD")
        time.sleep(2)   # la API pública pide no hacer muchas consultas seguidas

    tabla = pd.DataFrame(filas)
    columnas = ["gen", "variant_id", "ac_total", "an_total"] + [
        f"{tipo}_{poblacion}" for poblacion in POBLACIONES for tipo in ("ac", "an")]
    tabla = tabla.reindex(columns=columnas).fillna(0)
    tabla[columnas[2:]] = tabla[columnas[2:]].astype(int)
    tabla.to_csv(GNOMAD, index=False)
    REGISTRO.write_text("\n".join([
        f"Fecha de descarga: {datetime.date.today()}",
        f"Fuente: API de gnomAD ({API}), conjunto {CONJUNTO} (gnomAD v4, exomas + genomas sumados)",
        f"Genes: {', '.join(GENES)}; variantes: {len(tabla)}",
        "",
    ]), encoding="utf-8")
    print(f"Guardado: {GNOMAD} ({len(tabla)} variantes)")
    print(f"Guardado: {REGISTRO}")


# ---------------------------------------------------------------------------
# 2. Frecuencia de cada variante (la usan variantes_conocidas.py y reporte.py)
# ---------------------------------------------------------------------------
def leer_gnomad():
    if not GNOMAD.exists():
        return None
    return pd.read_csv(GNOMAD)


def identificador(cromosoma, posicion, ref, alt):
    """Como lo escribe gnomAD: '11-118313763-G-C' (VCF sin 'chr', en GRCh38)."""
    return f"{str(cromosoma).removeprefix('chr')}-{int(posicion)}-{ref}-{alt}"


def agregar_frecuencias(tabla, cromosoma="cromosoma", posicion="posicion", ref="ref", alt="alt"):
    """
    Agrega en_gnomad (True/False), af_gnomad (frecuencia total) y la población
    con la frecuencia más alta (af_max_poblacion, poblacion_max). Si gnomAD no se
    ha descargado, en_gnomad queda vacío (no se sabe) y no se aplica PM2.
    """
    gnomad = leer_gnomad()
    columnas_nuevas = ["en_gnomad", "af_gnomad", "af_max_poblacion", "poblacion_max"]
    if gnomad is None:
        for columna in columnas_nuevas:
            tabla[columna] = pd.NA
        return tabla

    gnomad = gnomad.set_index("variant_id")
    frecuencias = pd.DataFrame({poblacion: gnomad[f"ac_{poblacion}"] / gnomad[f"an_{poblacion}"]
                                for poblacion in GRUPOS_CONTINENTALES}).fillna(0)
    af_total = (gnomad["ac_total"] / gnomad["an_total"]).fillna(0)

    claves = [identificador(c, p, r, a) if pd.notna(p) and pd.notna(r) and pd.notna(a) else None
              for c, p, r, a in zip(tabla[cromosoma], tabla[posicion], tabla[ref], tabla[alt])]
    presente = [clave in gnomad.index and gnomad.at[clave, "ac_total"] > 0 if clave else pd.NA
                for clave in claves]
    tabla["en_gnomad"] = presente
    tabla["af_gnomad"] = [af_total[clave] if clave in af_total.index else 0.0 for clave in claves]
    tabla["af_max_poblacion"] = [frecuencias.loc[clave].max() if clave in frecuencias.index else 0.0
                                 for clave in claves]
    tabla["poblacion_max"] = [frecuencias.loc[clave].idxmax()
                              if clave in frecuencias.index and frecuencias.loc[clave].max() > 0 else ""
                              for clave in claves]
    return tabla


# ---------------------------------------------------------------------------
# 3. Riesgo por población
# ---------------------------------------------------------------------------
def texto_frecuencia(frecuencia, es_limite):
    """'1 de cada 2 000', '< 1 de cada 8 900' (límite superior) o 'sin datos'."""
    if pd.isna(frecuencia) or frecuencia <= 0:
        return "sin datos"
    return ("< " if es_limite else "") + uno_de_cada(frecuencia)


def uno_de_cada(frecuencia):
    """0.0005 → '1 de cada 2 000'. Sin dato (población sin alelos secuenciados) → 'sin datos'."""
    if pd.isna(frecuencia) or frecuencia <= 0:
        return "sin datos"
    return f"1 de cada {round(1 / frecuencia):,}".replace(",", " ")


def riesgo_por_poblacion(conocidas, gnomad):
    """
    Una fila por gen y población. q = suma de AC/AN de los alelos patogénicos de
    ClinVar del gen que están en gnomAD. Si no hay ninguno, q es el límite superior
    3/N (regla del 3), con N = mediana de AN de las variantes del gen en esa población.
    """
    patogenicas = conocidas[conocidas["grupo"] == "Patogenica"].dropna(subset=["PositionVCF"]).copy()
    patogenicas["variant_id"] = [identificador(c, p, r, a) for c, p, r, a in zip(
        patogenicas["Chromosome"], patogenicas["PositionVCF"],
        patogenicas["ReferenceAlleleVCF"], patogenicas["AlternateAlleleVCF"])]
    patogenicas["cambio"] = patogenicas["hgvs_p"].fillna(patogenicas["hgvs_c"])
    unidas = patogenicas.merge(gnomad.drop(columns="gen"), on="variant_id", how="inner")

    filas = []
    for gen in GENES:
        del_gen = unidas[unidas["gen"] == gen]
        for poblacion, nombre in {"total": "Todas (gnomAD completo)", **POBLACIONES}.items():
            ac, an = del_gen[f"ac_{poblacion}"], del_gen[f"an_{poblacion}"]
            frecuencia = (ac / an.where(an > 0)).fillna(0)
            q = float(frecuencia.sum())
            alelos_secuenciados = gnomad.loc[gnomad["gen"] == gen, f"an_{poblacion}"].median()
            es_limite = q == 0
            if es_limite:
                # Regla del 3; si en esa población no se secuenció nada, no hay dato
                q = 3 / alelos_secuenciados if alelos_secuenciados and alelos_secuenciados > 0 else float("nan")
            principal = ""
            if not es_limite:
                mayor = frecuencia.idxmax()
                principal = (f"{del_gen.at[mayor, 'cambio']} "
                             f"({frecuencia[mayor] / frecuencia.sum():.0%} de q)")
            filas.append({
                "gen": gen, "poblacion": poblacion, "nombre_poblacion": nombre,
                "alelos_patogenicos_vistos": int(ac.sum()),
                "variantes_patogenicas_vistas": int((ac > 0).sum()),
                "alelos_secuenciados": int(alelos_secuenciados) if pd.notna(alelos_secuenciados) else 0,
                "q": q, "q_es_limite_superior": es_limite,
                "portadores": 2 * q * (1 - q), "afectados": q ** 2,
                "variante_principal": principal,
            })
    return pd.DataFrame(filas)


def leer_riesgo():
    if not RIESGO.exists():
        return None
    return pd.read_csv(RIESGO, keep_default_na=False)


def riesgo_familiar(estado, q, es_limite):
    """
    Riesgo para los hijos del paciente si su pareja es de la misma población.
    Bayes con la previa de la población: la pareja es portadora con probabilidad 2q.
      - paciente portador: hijo afectado = P(pareja portadora) × 1/4 = 2q/4
      - paciente con las dos copias alteradas: hijo afectado = P(pareja portadora) × 1/2 = q
    """
    pareja = 2 * q * (1 - q)
    hijo = {"portador": pareja / 4, "portador_revisar": pareja / 4, "compatible": pareja / 2}.get(estado)
    if hijo is None:
        return ""
    if pd.isna(pareja):
        return "sin datos de esa población en gnomAD"
    return (f"pareja de la misma población portadora: {texto_frecuencia(pareja, es_limite)}; "
            f"hijo afectado: {texto_frecuencia(hijo, es_limite)}")


def riesgo():
    gnomad = leer_gnomad()
    if gnomad is None:
        raise SystemExit(f"No se encontró {GNOMAD}. Primero: python analisis/poblaciones.py descargar")
    conocidas = pd.read_csv(VARIANTES_CONOCIDAS)
    tabla = riesgo_por_poblacion(conocidas, gnomad)
    tabla.to_csv(RIESGO, index=False)

    vista = tabla.assign(
        portadores=[texto_frecuencia(p, limite)
                    for p, limite in zip(tabla["portadores"], tabla["q_es_limite_superior"])],
        afectados=[texto_frecuencia(a, limite)
                   for a, limite in zip(tabla["afectados"], tabla["q_es_limite_superior"])])
    for gen in GENES:
        print(f"\n{gen}")
        print(vista[vista["gen"] == gen][["nombre_poblacion", "alelos_patogenicos_vistos",
                                          "alelos_secuenciados", "portadores", "afectados",
                                          "variante_principal"]].to_string(index=False))
    print(f"\nGuardado: {RIESGO}")


def main():
    pasos = {"descargar": descargar, "riesgo": riesgo}
    if len(sys.argv) != 2 or sys.argv[1] not in pasos:
        raise SystemExit("Uso: python analisis/poblaciones.py descargar|riesgo")
    pasos[sys.argv[1]]()


if __name__ == "__main__":
    main()
