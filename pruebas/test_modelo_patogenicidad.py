"""
Pruebas del Random Forest (analisis/modelo_patogenicidad.py). No lo vuelven a
entrenar (tarda un minuto y necesita ClinVar): revisan las características y
la tabla que generó, datos/modelo/probabilidad_por_cambio.csv.
"""

import pandas as pd
import pytest

import modelo_patogenicidad as mp
import variantes_conocidas as vc


def test_caracteristicas_leu_pro():
    c = mp.caracteristicas("L", "P")
    assert c["blosum62"] == -3 and c["grantham"] == 98
    assert c["prolina"] == 1 and c["cisteina"] == 0
    assert c["cambio_hidrofobicidad"] == pytest.approx(-5.4)   # de hidrofóbica a no


def test_caracteristicas_carga_y_aromaticos():
    assert mp.caracteristicas("D", "K")["cambio_carga"] == 2      # de −1 a +1
    assert mp.caracteristicas("Y", "C")["aromatico"] == 1         # pierde el anillo
    assert mp.caracteristicas("Y", "F")["aromatico"] == 0         # sigue aromático


@pytest.fixture(scope="module")
def tabla_modelo():
    return pd.read_csv("datos/modelo/probabilidad_por_cambio.csv")


def test_tabla_tiene_los_380_cambios(tabla_modelo):
    assert len(tabla_modelo) == 20 * 19
    assert not tabla_modelo.duplicated(["aa_ref", "aa_alt"]).any()
    assert tabla_modelo["prob_rf"].between(0, 1).all()


def test_cambios_drasticos_mas_probables_que_conservadores(tabla_modelo):
    prob = tabla_modelo.set_index(["aa_ref", "aa_alt"])["prob_rf"]
    assert prob[("C", "R")] > prob[("L", "I")]
    assert prob[("G", "V")] > prob[("V", "I")]


def test_prob_rf_en_variantes_conocidas(tabla_modelo):
    tabla = pd.read_csv("datos/ejemplos/variantes_conocidas.csv")
    missense = tabla["consecuencia"] == "missense"
    assert tabla.loc[missense, "prob_rf"].notna().all()
    assert tabla.loc[~missense, "prob_rf"].isna().all()
    # El valor es el de la tabla del modelo para ese par
    fila = tabla[(tabla["gen"] == "CD3D") & (tabla["hgvs_p"] == "p.Leu152Pro")].iloc[0]
    prob = tabla_modelo.set_index(["aa_ref", "aa_alt"]).loc[("L", "P"), "prob_rf"]
    assert fila["prob_rf"] == prob


def test_cd3_no_estaba_en_el_entrenamiento():
    # Se comprueba en el código: el filtro excluye los 4 genes
    assert set(vc.GENES) == {"CD3D", "CD3E", "CD3G", "CD247"}
    registro = open("datos/modelo/registro_modelo.txt", encoding="utf-8").read()
    assert "sin CD3D, CD3E, CD3G ni CD247" in registro
