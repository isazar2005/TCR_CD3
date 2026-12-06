"""
Pruebas del Random Forest (analisis/modelo_patogenicidad.py). No lo vuelven a
entrenar (tarda un minuto y necesita ClinVar y UniProt): revisan las
características y la tabla que generó, datos/modelo/probabilidad_cd3.csv.
"""

import pandas as pd
import pytest

import modelo_patogenicidad as mp

# Fila del TSV de UniProt de CD3E (copiada de la descarga, recortada)
FILA_CD3E = {
    "Signal peptide": "SIGNAL 1..22",
    "Transmembrane": 'TRANSMEM 127..152; /note="Helical"; /evidence="ECO:0000255"',
    "Domain [FT]": 'DOMAIN 32..112; /note="Ig-like"; DOMAIN 178..205; /note="ITAM"; /evidence="ECO:0000255"',
    "Region": 'REGION 161..207; /note="Disordered"; /evidence="ECO:0000256|SAM:MobiDB-lite"',
    "Modified residue": 'MOD_RES 188; /note="Phosphotyrosine"; MOD_RES 199; /note="Phosphotyrosine"',
    "Glycosylation": "",
    "Disulfide bond": 'DISULFID 49..98; /evidence="ECO:0000269|PubMed:15136729"',
}


# ---------------------------------------------------------------------------
# Características del cambio
# ---------------------------------------------------------------------------
def test_caracteristicas_leu_pro():
    c = mp.caracteristicas("L", "P")
    assert c["blosum62"] == -3 and c["grantham"] == 98
    assert c["prolina"] == 1 and c["cisteina"] == 0
    assert c["cambio_hidrofobicidad"] == pytest.approx(-5.4)   # de hidrofóbica a no


def test_caracteristicas_carga_y_aromaticos():
    assert mp.caracteristicas("D", "K")["cambio_carga"] == 2      # de −1 a +1
    assert mp.caracteristicas("Y", "C")["aromatico"] == 1         # pierde el anillo
    assert mp.caracteristicas("Y", "F")["aromatico"] == 0         # sigue aromático


# ---------------------------------------------------------------------------
# Características de la posición (regiones de UniProt)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("texto, esperado", [("207", 207), ("<1", 1), ("?", None), ("", None)])
def test_numero(texto, esperado):
    assert mp.numero(texto) == esperado


def test_mapa_de_cd3e():
    mapa = mp.mapa_de_posiciones(207, mp.rasgos(FILA_CD3E))
    assert mapa["peptido_senal"][1:23].all() and not mapa["peptido_senal"][23]
    assert mapa["transmembrana"][127] and mapa["transmembrana"][152] and not mapa["transmembrana"][153]
    assert mapa["dominio"][32] and mapa["dominio"][190] and not mapa["dominio"][140]
    assert mapa["sitio_modificado"][188] and mapa["sitio_modificado"][199]
    # El puente disulfuro marca las dos cisteínas, no todo lo que hay entre ellas
    assert mapa["puente_disulfuro"][49] and mapa["puente_disulfuro"][98]
    assert not mapa["puente_disulfuro"][70]
    assert "desordenada" not in mapa    # no se usa (anotación dispareja en CD3)


def test_posicion_solo_si_coincide_el_aminoacido():
    secuencia = "M" * 19 + "W" + "A" * 187           # 207 aa, W en la posición 20
    proteoma = {"CD3E": [("P07766", secuencia, mp.mapa_de_posiciones(207, mp.rasgos(FILA_CD3E)))]}
    fila = mp.caracteristicas_posicion(proteoma, "CD3E", 20, "W")
    assert fila["peptido_senal"] == 1
    assert fila["posicion_relativa"] == pytest.approx(20 / 207)
    assert mp.caracteristicas_posicion(proteoma, "CD3E", 20, "A") is None   # otra isoforma
    assert mp.caracteristicas_posicion(proteoma, "OTRO", 20, "W") is None


# ---------------------------------------------------------------------------
# Tabla generada para CD3
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def tabla_modelo():
    return pd.read_csv("datos/modelo/probabilidad_cd3.csv")


def test_tabla_tiene_todas_las_missense_de_cd3(tabla_modelo):
    longitudes = {"CD3D": 171, "CD3E": 207, "CD3G": 182, "CD247": 164}
    assert len(tabla_modelo) == sum(longitudes.values()) * 19
    assert not tabla_modelo.duplicated(["gen", "posicion_proteina", "aa_ref", "aa_alt"]).any()
    assert tabla_modelo["prob_rf"].between(0, 1).all()


def test_las_tirosinas_del_itam_valen_lo_mismo_en_las_4_proteinas(tabla_modelo):
    # Por esto se quitó "región desordenada": antes Y149 de CD3D daba 0.81 y Y188 de CD3E 0.42
    nucleo = {"CD3D": [149, 160], "CD3E": [188, 199], "CD3G": [160, 171],
              "CD247": [72, 83, 111, 123, 142, 153]}
    tirosinas = pd.concat([tabla_modelo[(tabla_modelo["gen"] == gen)
                                        & tabla_modelo["posicion_proteina"].isin(posiciones)
                                        & (tabla_modelo["aa_alt"] == "C")]
                           for gen, posiciones in nucleo.items()])
    assert len(tirosinas) == 12 and (tirosinas["aa_ref"] == "Y").all()
    assert tirosinas["prob_rf"].max() - tirosinas["prob_rf"].min() < 0.05


def test_prob_rf_en_variantes_conocidas(tabla_modelo):
    tabla = pd.read_csv("datos/ejemplos/variantes_conocidas.csv")
    missense = tabla["consecuencia"] == "missense"
    assert tabla.loc[missense, "prob_rf"].notna().all()
    assert tabla.loc[~missense, "prob_rf"].isna().all()
    fila = tabla[(tabla["gen"] == "CD3D") & (tabla["hgvs_p"] == "p.Leu152Pro")].iloc[0]
    prob = tabla_modelo.set_index(["gen", "posicion_proteina", "aa_ref", "aa_alt"]).loc[
        ("CD3D", 152, "L", "P"), "prob_rf"]
    assert fila["prob_rf"] == prob


def test_registro_del_modelo():
    registro = open("datos/modelo/registro_modelo.txt", encoding="utf-8").read()
    assert "sin CD3D, CD3E, CD3G ni CD247" in registro
    assert "UniProt release" in registro
