"""
Pruebas del marco bayesiano de ACMG (analisis/bayes_acmg.py) y de la calibración
del Random Forest (datos/modelo/calibracion_rf.csv).
"""

import pandas as pd
import pytest

import bayes_acmg as ba
import modelo_patogenicidad as mp


# ---------------------------------------------------------------------------
# Regla de Bayes y clases (Tavtigian 2018 y 2020)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("factores, probabilidad, clase", [
    ([], 0.10, "VUS"),                                   # solo la previa
    ([350], 0.975, "Probablemente patogénica"),          # PVS1 solo
    ([4.33, 18.7], 0.900, "Probablemente patogénica"),   # 6 puntos (justo en el borde)
    ([350, 4.33], 0.994, "Patogénica"),                  # 10 puntos
    ([1 / 2.08], 0.051, "Probablemente benigna"),        # −1 punto
    ([1 / 2.08, 1 / 4.33, 1 / 18.7], 0.0007, "Benigna"),  # −7 puntos
    ([1 / 4.33, 1 / 18.7], 0.0014, "Probablemente benigna"),  # −6 puntos
    ([350, 1 / 2.08], 0.949, "Probablemente patogénica"),   # 7 puntos
])
def test_probabilidad_y_clase(factores, probabilidad, clase):
    lista = [("X", factor) for factor in factores]
    posterior = ba.probabilidad_posterior(lista)
    assert posterior == pytest.approx(probabilidad, abs=0.001)
    assert ba.clase(ba.puntos(lista)) == clase


def test_puntos():
    assert ba.puntos([("PVS1", 350)]) == 8
    assert ba.puntos([("PM1", 4.33), ("PP3_fuerte", 18.7)]) == 6
    assert ba.puntos([("BP7", 1 / 2.08)]) == -1


@pytest.mark.parametrize("lr, esperado", [
    (26.7, ("patogenica", "fuerte")), (6.3, ("patogenica", "moderada")),
    (3.4, ("patogenica", "apoyo")), (1.9, ("", "")), (0.52, ("", "")),
    (0.33, ("benigna", "apoyo")), (0.19, ("benigna", "moderada")), (0.01, ("benigna", "fuerte")),
])
def test_fuerza_por_lr(lr, esperado):
    assert ba.fuerza_por_lr(lr) == esperado


def test_calibrar_cuenta_bien():
    # 2 patogénicas y 2 benignas: una de cada en 0.0–0.1 → LR 1
    calibracion = mp.calibrar([0.05, 0.05, 0.95, 0.95], [1, 0, 0, 1])
    assert len(calibracion) == 10
    assert calibracion.loc[0, "LR"] == 1.0


# ---------------------------------------------------------------------------
# Evidencias de cada variante
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def calibracion():
    return ba.leer_calibracion()


@pytest.mark.parametrize("fila, codigos", [
    ({"consecuencia": "nonsense"}, ["PVS1"]),
    ({"consecuencia": "splicing"}, ["PVS1"]),
    ({"consecuencia": "perdida_inicio"}, ["PVS1_moderada"]),
    ({"consecuencia": "perdida_stop"}, ["PM4"]),
    ({"consecuencia": "sinonima"}, ["BP7"]),
    ({"consecuencia": "intronica"}, ["BP7"]),
    ({"consecuencia": "region_splicing"}, []),      # sin predictor de splicing
    ({"consecuencia": "UTR_3"}, []),
    ({"consecuencia": "missense", "nucleo_ITAM": "Y1", "prob_rf": 0.95}, ["PM1", "PP3_fuerte"]),
    ({"consecuencia": "missense", "nucleo_ITAM": "", "prob_rf": 0.85}, ["PP3_moderada"]),
    ({"consecuencia": "missense", "nucleo_ITAM": "", "prob_rf": 0.5}, []),
    ({"consecuencia": "missense", "nucleo_ITAM": "", "prob_rf": 0.05}, ["BP4_moderada"]),
])
def test_evidencias(fila, codigos, calibracion):
    assert [codigo for codigo, _ in ba.evidencias(fila, calibracion)] == codigos


def test_ba1_gana_a_todo():
    tabla = pd.DataFrame([{"consecuencia": "nonsense", "nucleo_ITAM": "", "prob_rf": None,
                           "frecuencia_gnomad": 0.12}])
    fila = ba.anotar(tabla).iloc[0]
    assert fila["clase_acmg"] == "Benigna" and fila["evidencia_acmg"].startswith("BA1")


def test_sin_consecuencia_queda_vacia():
    tabla = pd.DataFrame([{"consecuencia": None, "nucleo_ITAM": "", "prob_rf": None}])
    assert ba.anotar(tabla).iloc[0]["clase_acmg"] == ""


# ---------------------------------------------------------------------------
# Calibración guardada y validación a ciegas contra ClinVar
# ---------------------------------------------------------------------------
def test_calibracion_guardada(calibracion):
    assert len(calibracion) == 10
    assert calibracion["LR"].is_monotonic_increasing      # más prob_rf, más patogénicas
    assert calibracion["evidencia"].iloc[-1].startswith("PP3")
    assert calibracion["evidencia"].iloc[0].startswith("BP4")


def test_validacion_a_ciegas_contra_clinvar():
    # El marco bayesiano no usa la clasificación de ClinVar: no debe contradecirla
    tabla = pd.read_csv("datos/ejemplos/variantes_conocidas.csv", keep_default_na=False)
    patogenicas = tabla[tabla["grupo"] == "Patogenica"]
    benignas = tabla[tabla["grupo"] == "Benigna"]
    assert not patogenicas["clase_acmg"].isin(["Benigna", "Probablemente benigna"]).any()
    assert not benignas["clase_acmg"].isin(["Patogénica", "Probablemente patogénica"]).any()


def test_leu_pro_del_nucleo_del_itam_probablemente_patogenica():
    tabla = pd.read_csv("datos/ejemplos/variantes_conocidas.csv", keep_default_na=False)
    for gen, cambio in [("CD3D", "p.Leu152Pro"), ("CD3G", "p.Leu174Pro")]:
        fila = tabla[(tabla["gen"] == gen) & (tabla["hgvs_p"] == cambio)].iloc[0]
        assert fila["clase_acmg"] == "Probablemente patogénica"
