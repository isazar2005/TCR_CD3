"""
Pruebas de la anotación con VEP (analisis/vep.py y reporte.generar_reporte con
usar_vep=True). No usan internet: leen una respuesta real de la API guardada en
pruebas/datos/respuesta_vep_variantes_nuevas.json.
"""

import json
import urllib.error
from pathlib import Path

import pandas as pd
import pytest

import reporte
import vep

RESPUESTA = Path("pruebas/datos/respuesta_vep_variantes_nuevas.json")
VCF_NUEVAS = "datos/ejemplos/paciente_variantes_nuevas.vcf"


@pytest.fixture
def respuesta_guardada():
    return json.loads(RESPUESTA.read_text())


@pytest.fixture
def sin_internet(monkeypatch, respuesta_guardada):
    """Reemplaza las consultas a Ensembl por la respuesta guardada."""
    referencia = {(c, p, r): seq for c, p, r, seq in respuesta_guardada["referencia"]}
    monkeypatch.setattr(vep, "consultar_vep", lambda variantes: respuesta_guardada["vep"])
    monkeypatch.setattr(vep, "consultar_referencia", lambda variantes: referencia)


# ---------------------------------------------------------------------------
# Leer la respuesta de VEP
# ---------------------------------------------------------------------------
def test_leer_respuesta_vep(respuesta_guardada):
    tabla = vep.leer_respuesta_vep(respuesta_guardada["vep"]).set_index("posicion")
    tyr188 = tabla.loc[118314490]
    assert tyr188["gen_vep"] == "CD3E"
    assert tyr188["transcrito_vep"].startswith("NM_000733")   # el transcrito de ClinVar
    assert tyr188["hgvs_c"] == "c.563A>T"
    assert tyr188["hgvs_p"] == "p.Tyr188Phe"
    assert tyr188["sift"] == "deleterious"
    assert tabla.loc[118349922, "hgvs_p"] == "p.Cys87Ser"


@pytest.mark.parametrize("hgvs, esperado", [
    ("NM_000733.4:c.498G>A", "c.498G>A"),
    ("NP_000724.1:p.Ala166%3D", "p.Ala166="),   # VEP a veces escribe "=" como %3D
    (None, None),
])
def test_sin_prefijo(hgvs, esperado):
    assert vep.sin_prefijo(hgvs) == esperado


def test_elegir_transcrito_prefiere_el_de_clinvar():
    transcritos = [{"transcript_id": "XM_011542861.3", "gene_symbol": "CD3E"},
                   {"transcript_id": "NM_000733.4", "gene_symbol": "CD3E"}]
    assert vep.elegir_transcrito(transcritos)["transcript_id"] == "NM_000733.4"
    assert vep.elegir_transcrito([{"transcript_id": "NM_000546.6", "gene_symbol": "TP53"}]) is None


def test_frecuencia_gnomad_usa_el_alelo_de_vep():
    # Inserción C>CT: VEP la escribe "-/T" y guarda la frecuencia bajo "T"
    colocalizadas = [{"frequencies": {"T": {"gnomadg": 0.11, "gnomade": 0.0}}}]
    assert vep.frecuencia_gnomad(colocalizadas, "T") == 0.11
    assert vep.frecuencia_gnomad(colocalizadas, "CT") is None
    assert vep.frecuencia_gnomad([], "A") is None


# ---------------------------------------------------------------------------
# Reporte con VEP
# ---------------------------------------------------------------------------
def test_reporte_con_vep(sin_internet):
    tabla = reporte.generar_reporte(VCF_NUEVAS, usar_vep=True).set_index("posicion")
    assert (tabla["anotada_con"] == "VEP").sum() == 4
    # Las mismas reglas que las de ClinVar
    tyr188 = tabla.loc[118314490]
    assert tyr188["nucleo_ITAM"] == "Y1" and tyr188["prioridad"] == "Alta"
    assert "anotada con VEP" in tyr188["motivo"]
    assert tabla.loc[118313763, "conservada"] == "si"            # D137H, transmembrana
    assert tabla.loc[118313763, "prioridad"] == "Alta"
    assert tabla.loc[118349922, "cigosidad"] == "homocigota"     # C87S de CD3G
    # La misma posición, con REF buena y con REF falsa
    en_118313000 = tabla.loc[[118313000]].set_index("ref")
    assert en_118313000.loc["G", "prioridad"] == "Baja"          # intrónica profunda
    assert en_118313000.loc["C", "prioridad"] == "No evaluable"
    assert "no es la de GRCh38" in en_118313000.loc["C", "motivo"]
    assert en_118313000.loc["C", "anotada_con"] == ""            # no se anota un alelo equivocado


def test_sin_vep_quedan_sin_anotar():
    tabla = reporte.generar_reporte(VCF_NUEVAS)   # sin --vep no se consulta nada
    assert (tabla["anotada_con"] == "").all()
    # Las 3 de los exones quedan pendientes de VEP. En 118313000 la buena se ubica con
    # los exones MANE (intrónica profunda) y la de REF falsa se detecta con la secuencia
    # de GRCh38 guardada (referencia.py), sin internet
    exonicas = tabla[tabla["splicing_mane"] == "exonica"]
    assert len(exonicas) == 3
    assert (exonicas["prioridad"] == "Media").all()
    assert exonicas["motivo"].str.contains("correr con --vep").all()
    en_118313000 = tabla[tabla["posicion"] == 118313000].set_index("ref")
    assert en_118313000.loc["G", "prioridad"] == "Baja"
    assert en_118313000.loc["G", "posicion_splicing"] == "exón 6, donador +134"
    assert en_118313000.loc["C", "prioridad"] == "No evaluable"
    assert "no es la de GRCh38" in en_118313000.loc["C", "motivo"]


def test_la_ref_se_comprueba_sin_consultar_ensembl(monkeypatch, respuesta_guardada):
    """Las 5 variantes están dentro de la secuencia guardada: no se pide la REF a Ensembl."""
    def no_deberia_llamarse(_variantes):
        raise AssertionError("se consultó la REF en Ensembl")
    monkeypatch.setattr(vep, "consultar_referencia", no_deberia_llamarse)
    monkeypatch.setattr(vep, "consultar_vep", lambda variantes: respuesta_guardada["vep"])
    tabla = reporte.generar_reporte(VCF_NUEVAS, usar_vep=True)
    assert (tabla["ref_genoma"] != "").all()


def test_si_falla_la_api_sigue_sin_vep(monkeypatch):
    def sin_conexion(_variantes):
        raise urllib.error.URLError("sin conexión")
    monkeypatch.setattr(vep, "consultar_vep", sin_conexion)
    tabla = reporte.generar_reporte(VCF_NUEVAS, usar_vep=True)
    assert "No se pudo consultar VEP" in tabla.attrs["aviso_vep"]
    assert (tabla["anotada_con"] == "").all()


# ---------------------------------------------------------------------------
# Reglas nuevas de prioridad
# ---------------------------------------------------------------------------
def fila_vep(**cambios):
    fila = {"calidad_ok": "PASA", "gen": "CD3E", "en_clinvar": False, "anotada_con": "VEP",
            "grupo": None, "consecuencia": "missense", "regiones": "", "nucleo_ITAM": "",
            "conservada": "", "ref": "G", "ref_genoma": "G", "frecuencia_gnomad": None}
    fila.update(cambios)
    return pd.Series(fila)


@pytest.mark.parametrize("cambios, esperada", [
    ({"frecuencia_gnomad": 0.12}, "Baja"),                         # BA1: > 5 %
    ({"frecuencia_gnomad": 0.12, "nucleo_ITAM": "Y1"}, "Baja"),    # BA1 gana a todo menos a patogénica
    ({"frecuencia_gnomad": 0.0001, "nucleo_ITAM": "Y1"}, "Alta"),
    ({"frecuencia_gnomad": 0.12, "grupo": "Patogenica", "en_clinvar": True,
      "anotada_con": "ClinVar"}, "Alta"),
    ({"ref_genoma": "A"}, "No evaluable"),
])
def test_prioridad_con_vep(cambios, esperada):
    assert reporte.prioridad(fila_vep(**cambios))[0] == esperada
