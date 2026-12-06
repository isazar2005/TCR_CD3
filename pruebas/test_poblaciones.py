"""
Pruebas de las frecuencias de gnomAD y del riesgo por población
(analisis/poblaciones.py), y de su uso en bayes_acmg.py y reporte.py.
"""

import math

import pandas as pd
import pytest

import bayes_acmg as ba
import poblaciones as pb
import reporte


# ---------------------------------------------------------------------------
# Leer la respuesta de gnomAD
# ---------------------------------------------------------------------------
def test_leer_respuesta_suma_exomas_y_genomas():
    variantes = [{
        "variant_id": "11-1000-G-A",
        "exome": {"ac": 2, "an": 100, "populations": [{"id": "amr", "ac": 1, "an": 40},
                                                      {"id": "XX", "ac": 1, "an": 50}]},
        "genome": {"ac": 1, "an": 20, "populations": [{"id": "amr", "ac": 1, "an": 10}]},
    }]
    fila = pb.leer_respuesta("CD3E", variantes)[0]
    assert (fila["ac_total"], fila["an_total"]) == (3, 120)
    assert (fila["ac_amr"], fila["an_amr"]) == (2, 50)
    assert "ac_XX" not in fila   # los grupos por sexo no se usan


def test_identificador():
    assert pb.identificador("chr11", 118313763, "G", "C") == "11-118313763-G-C"


@pytest.mark.parametrize("frecuencia, limite, texto", [
    (0.0005, False, "1 de cada 2 000"), (0.0005, True, "< 1 de cada 2 000"),
    (float("nan"), True, "sin datos"), (0, False, "sin datos"),
])
def test_texto_frecuencia(frecuencia, limite, texto):
    assert pb.texto_frecuencia(frecuencia, limite) == texto


# ---------------------------------------------------------------------------
# Riesgo por población (Hardy-Weinberg y regla del 3)
# ---------------------------------------------------------------------------
def tablas_de_prueba():
    conocidas = pd.DataFrame([
        {"gen": "CD3E", "grupo": "Patogenica", "Chromosome": "11", "PositionVCF": 100, "ReferenceAlleleVCF": "C",
         "AlternateAlleleVCF": "T", "hgvs_p": "p.Arg1Ter", "hgvs_c": "c.1C>T"},
        {"gen": "CD3E", "grupo": "Benigna", "Chromosome": "11", "PositionVCF": 200, "ReferenceAlleleVCF": "A",
         "AlternateAlleleVCF": "G", "hgvs_p": "p.Ala2=", "hgvs_c": "c.6A>G"},
    ])
    fila = {"gen": "CD3E", "ac_total": 10, "an_total": 10000}
    for poblacion in pb.POBLACIONES:
        fila[f"ac_{poblacion}"], fila[f"an_{poblacion}"] = 0, 1000
    fila["ac_amr"] = 2
    patogenica = {**fila, "variant_id": "11-100-C-T"}
    benigna = {**fila, "variant_id": "11-200-A-G", "ac_amr": 500}   # no cuenta: es benigna
    return conocidas, pd.DataFrame([patogenica, benigna])


def test_riesgo_hardy_weinberg():
    conocidas, gnomad = tablas_de_prueba()
    riesgo = pb.riesgo_por_poblacion(conocidas, gnomad).set_index(["gen", "poblacion"])
    amr = riesgo.loc[("CD3E", "amr")]
    assert amr["q"] == pytest.approx(0.002)                 # 2 / 1000, solo la patogénica
    assert amr["portadores"] == pytest.approx(2 * 0.002 * 0.998)
    assert amr["afectados"] == pytest.approx(0.002 ** 2)
    assert not amr["q_es_limite_superior"]
    assert amr["variante_principal"].startswith("p.Arg1Ter")


def test_riesgo_regla_del_3():
    conocidas, gnomad = tablas_de_prueba()
    riesgo = pb.riesgo_por_poblacion(conocidas, gnomad).set_index(["gen", "poblacion"])
    afr = riesgo.loc[("CD3E", "afr")]                        # 0 alelos patogénicos vistos
    assert afr["q_es_limite_superior"]
    assert afr["q"] == pytest.approx(3 / 1000)


def test_riesgo_familiar():
    q = 0.002
    texto = pb.riesgo_familiar("portador", q, False)
    assert pb.uno_de_cada(2 * q * (1 - q)) in texto          # pareja portadora: 2q
    assert pb.uno_de_cada(2 * q * (1 - q) / 4) in texto      # hijo: 2q × 1/4
    assert pb.riesgo_familiar("sin_alta", q, False) == ""
    assert "<" in pb.riesgo_familiar("compatible", q, True)  # límite superior


# ---------------------------------------------------------------------------
# PM2 y BA1 en el marco bayesiano
# ---------------------------------------------------------------------------
def codigos(fila):
    return [codigo for codigo, _ in ba.evidencias(fila, None)]


def test_pm2_solo_con_cobertura_de_exoma():
    assert "PM2_apoyo" in codigos({"consecuencia": "nonsense", "en_gnomad": False})
    assert "PM2_apoyo" in codigos({"consecuencia": "sinonima", "en_gnomad": False})
    assert "PM2_apoyo" not in codigos({"consecuencia": "intronica", "en_gnomad": False})
    assert "PM2_apoyo" not in codigos({"consecuencia": "nonsense", "en_gnomad": True})
    assert "PM2_apoyo" not in codigos({"consecuencia": "nonsense", "en_gnomad": pd.NA})   # sin datos


def test_pm2_tambien_si_es_muy_rara():
    # En gnomAD, pero en ningún grupo pasa de 0.05 % (ej. CD3D p.Leu152Pro, máx. 0.01 %)
    assert "PM2_apoyo" in codigos({"consecuencia": "missense", "en_gnomad": True,
                                   "af_max_poblacion": 0.0001})
    # Más frecuente que eso en algún grupo: no es lo bastante rara
    assert "PM2_apoyo" not in codigos({"consecuencia": "missense", "en_gnomad": True,
                                       "af_max_poblacion": 0.009})
    # Sinónima rara pero presente: no (se espera silenciosa)
    assert "PM2_apoyo" not in codigos({"consecuencia": "sinonima", "en_gnomad": True,
                                       "af_max_poblacion": 0.0001})
    assert "PM2_apoyo" not in codigos({"consecuencia": "missense", "en_gnomad": True,
                                       "af_max_poblacion": ba.FRECUENCIA_RARA})


def test_ba1_con_la_frecuencia_de_un_grupo():
    tabla = pd.DataFrame([{"consecuencia": "missense", "nucleo_ITAM": "", "prob_rf": 0.95,
                           "en_gnomad": True, "af_max_poblacion": 0.08}])
    assert ba.anotar(tabla).iloc[0]["clase_acmg"] == "Benigna"


# ---------------------------------------------------------------------------
# Datos generados y reporte
# ---------------------------------------------------------------------------
def test_tabla_de_riesgo_guardada():
    riesgo = pb.leer_riesgo()
    assert set(riesgo["gen"]) == set(pb.GENES)
    assert set(riesgo["poblacion"]) == {"total", *pb.POBLACIONES}
    cd247_fin = riesgo[(riesgo["gen"] == "CD247") & (riesgo["poblacion"] == "fin")].iloc[0]
    assert "p.Gln101Ter" in cd247_fin["variante_principal"]


def test_variantes_conocidas_tienen_frecuencia():
    tabla = pd.read_csv("datos/ejemplos/variantes_conocidas.csv")
    assert tabla["en_gnomad"].notna().all()
    assert (tabla.loc[tabla["en_gnomad"], "af_gnomad"] > 0).all()
    assert tabla["evidencia_acmg"].str.startswith("BA1").sum() > 0


def test_reporte_con_poblacion():
    tabla = reporte.generar_reporte("datos/ejemplos/paciente_prueba.vcf", poblacion="amr")
    resumen = tabla.attrs["resumen_genes"].set_index("gen")
    assert "riesgo_familiar" in resumen
    assert "hijo afectado" in resumen.loc["CD3D", "riesgo_familiar"]     # portador
    assert "hijo afectado" in resumen.loc["CD3G", "riesgo_familiar"]     # compatible
    assert resumen.loc["CD3E", "riesgo_familiar"] == ""                  # posible compuesto: no se calcula


def test_reporte_sin_poblacion():
    tabla = reporte.generar_reporte("datos/ejemplos/paciente_prueba.vcf")
    assert "riesgo_familiar" not in tabla.attrs["resumen_genes"]
