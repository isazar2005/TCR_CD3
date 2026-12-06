"""
Anotación de variantes que NO están en ClinVar con VEP (Variant Effect Predictor)
de Ensembl, usando su API REST: https://rest.ensembl.org/#VEP

AVISO DE PRIVACIDAD: la API envía las coordenadas de las variantes a los servidores
de Ensembl (Reino Unido). Sirve para datos simulados o públicos (como HG002). Con un
paciente real habría que instalar VEP en el computador (ensembl-vep + caché de
GRCh38, unos 25 GB); leer_respuesta_vep() sirve igual para su salida en JSON.

Qué se pide y para qué:
  - VEP: cambio en el ADN (c.) y en la proteína (p.) sobre el mismo transcrito que
    usa ClinVar (RefSeq, MANE Select), SIFT, PolyPhen y frecuencia en gnomAD.
  - Secuencia de GRCh38: para comprobar que la REF del VCF es la del genoma. VEP no
    lo comprueba (anota igual con la base del genoma), y una REF que no coincide
    suele significar un VCF en GRCh37 o mal formado.

Uso: desde reporte.py, con  python analisis/reporte.py archivo.vcf --vep
"""

import json
import urllib.request
from urllib.parse import unquote

import pandas as pd

SERVIDOR = "https://rest.ensembl.org"
# refseq=1: transcritos NM_ (los de ClinVar); hgvs=1: nomenclatura c. y p.;
# af_gnomade/af_gnomadg: frecuencias de gnomAD (exomas y genomas)
OPCIONES_VEP = "refseq=1&hgvs=1&mane=1&af_gnomade=1&af_gnomadg=1"
MAXIMO_POR_CONSULTA = 200   # límite de la API para un POST
ESPERA_MAXIMA = 60          # segundos

# Transcritos de ClinVar (MANE Select) sin la versión: se acepta cualquier versión
TRANSCRITOS = {"CD3D": "NM_000732", "CD3E": "NM_000733", "CD3G": "NM_000073", "CD247": "NM_198053"}

AVISO_PRIVACIDAD = ("VEP en línea envía a Ensembl (Reino Unido) las coordenadas de las variantes "
                    "que no están en ClinVar. Úsalo solo con datos simulados o públicos.")


# ---------------------------------------------------------------------------
# 1. Consultar la API
# ---------------------------------------------------------------------------
def pedir_json(ruta, datos):
    """POST a la API de Ensembl con un cuerpo JSON; devuelve la respuesta ya leída."""
    pedido = urllib.request.Request(
        SERVIDOR + ruta, data=json.dumps(datos).encode(),
        headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(pedido, timeout=ESPERA_MAXIMA) as respuesta:
        return json.load(respuesta)


def en_pedazos(lista, tamano=MAXIMO_POR_CONSULTA):
    for inicio in range(0, len(lista), tamano):
        yield lista[inicio:inicio + tamano]


def consultar_vep(variantes):
    """
    variantes: tabla con cromosoma, posicion, ref y alt.
    Se envían en formato VCF ("11 118313852 . G A . . ."); devuelve la lista de
    resultados de VEP (uno por variante).
    """
    lineas = [f"{v.cromosoma} {v.posicion} . {v.ref} {v.alt} . . ." for v in variantes.itertuples()]
    resultados = []
    for pedazo in en_pedazos(lineas):
        resultados += pedir_json(f"/vep/homo_sapiens/region?{OPCIONES_VEP}", {"variants": pedazo})
    return resultados


def consultar_referencia(variantes):
    """{(cromosoma, posicion, ref): base(s) de GRCh38 en esas posiciones}."""
    claves = [(v.cromosoma, v.posicion, v.ref) for v in variantes.itertuples()]
    regiones = [f"{c}:{p}..{p + len(r) - 1}:1" for c, p, r in claves]
    secuencias = []
    for pedazo in en_pedazos(regiones, 50):   # límite de la API de secuencias
        secuencias += pedir_json("/sequence/region/human?coord_system_version=GRCh38",
                                 {"regions": pedazo})
    return {clave: s["seq"].upper() for clave, s in zip(claves, secuencias)}


# ---------------------------------------------------------------------------
# 2. Leer la respuesta
# ---------------------------------------------------------------------------
def elegir_transcrito(transcritos):
    """El transcrito de ClinVar (MANE Select) de uno de los 4 genes; None si no hay."""
    for t in transcritos:
        prefijo = TRANSCRITOS.get(t.get("gene_symbol"))
        if prefijo and str(t.get("transcript_id", "")).startswith(prefijo):
            return t
    for t in transcritos:   # por si el transcrito cambió de número: el MANE Select
        if t.get("gene_symbol") in TRANSCRITOS and t.get("mane_select"):
            return t
    return None


def frecuencia_gnomad(colocalizadas, alt):
    """
    Frecuencia más alta del ALT en gnomAD (exomas o genomas, población total).
    alt es el alelo como lo escribe VEP (recortado: la inserción C>CT es "T").
    """
    valores = []
    for variante in colocalizadas:
        del_alelo = (variante.get("frequencies") or {}).get(alt, {})
        valores += [del_alelo[k] for k in ("gnomade", "gnomadg") if k in del_alelo]
    return max(valores) if valores else None


def sin_prefijo(hgvs):
    """'NM_000733.4:c.498G>A' -> 'c.498G>A'. VEP escribe '=' como '%3D' a veces."""
    if not hgvs:
        return None
    return unquote(hgvs.split(":", 1)[1])


def leer_respuesta_vep(resultados):
    """Una fila por variante con lo que usa el reporte."""
    filas = []
    for r in resultados:
        cromosoma, posicion, _id, ref, alt = r["input"].split()[:5]
        transcrito = elegir_transcrito(r.get("transcript_consequences", []))
        colocalizadas = r.get("colocated_variants", [])
        alt_vep = r.get("allele_string", "/" + alt).split("/")[-1]   # "-/T" -> "T"
        filas.append({
            "cromosoma": cromosoma.removeprefix("chr"),
            "posicion": int(posicion),
            "ref": ref,
            "alt": alt,
            "gen_vep": transcrito.get("gene_symbol") if transcrito else None,
            "transcrito_vep": transcrito.get("transcript_id") if transcrito else None,
            "hgvs_c": sin_prefijo(transcrito.get("hgvsc")) if transcrito else None,
            "hgvs_p": sin_prefijo(transcrito.get("hgvsp")) if transcrito else None,
            "consecuencia_vep": ",".join(transcrito.get("consequence_terms", []))
                                if transcrito else r.get("most_severe_consequence"),
            "sift": transcrito.get("sift_prediction") if transcrito else None,
            "polyphen": transcrito.get("polyphen_prediction") if transcrito else None,
            "frecuencia_gnomad": frecuencia_gnomad(colocalizadas, alt_vep),
            "rsid": next((c["id"] for c in colocalizadas if str(c.get("id", "")).startswith("rs")), None),
        })
    return pd.DataFrame(filas)
