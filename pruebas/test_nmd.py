"""
Pruebas de la predicción de NMD (variantes_conocidas.predecir_nmd) y de cómo gradúa
PVS1 en el marco bayesiano (bayes_acmg.evidencia_pvs1). Coordenadas de ClinVar.
"""

import pandas as pd
import pytest

import bayes_acmg as ba
import reporte
import variantes_conocidas as vc


def nmd(gen, cromosoma, posicion, ref, alt, consecuencia="nonsense", hgvs_p=""):
    return vc.predecir_nmd(gen, cromosoma, posicion, ref, alt, consecuencia, hgvs_p)


def test_nonsense_en_un_exon_temprano_se_degrada():
    """CD247 p.Gln101Ter (c.301C>T), exón 5 de 8."""
    estado, nota = nmd("CD247", "1", 167435434, "G", "A")
    assert estado == "se_degrada" and "exón 5 de 8" in nota


def test_nonsense_en_el_ultimo_exon_escapa():
    """CD3D p.Arg155Ter (c.463C>T), exón 5 de 5. CD3D está en la hebra -."""
    fila = vc_fila("p.Arg155Ter")
    estado, nota = nmd("CD3D", "11", fila["PositionVCF"], fila["ReferenceAlleleVCF"],
                       fila["AlternateAlleleVCF"])
    assert estado == "escapa" and "último exón" in nota


def test_ultimos_50_nt_del_penultimo_exon():
    """CD247 p.Gln143Ter (c.427C>T): el exón 7 termina en c.429, a 2 nt."""
    fila = vc_fila("p.Gln143Ter")
    estado, nota = nmd("CD247", "1", fila["PositionVCF"], fila["ReferenceAlleleVCF"],
                       fila["AlternateAlleleVCF"])
    assert estado == "escapa" and "a 2 nt del final del penúltimo exón" in nota


def test_frameshift_con_y_sin_el_stop_nuevo():
    """
    CD3G p.Ile123fs (c.368del) está en el exón 4 de 7, a 71 nt del final del exón 4;
    después vienen el exón 5 (44 nt) y el 6 (84 nt). Sin saber dónde queda el stop se
    usa el inicio del corrimiento (se degrada, y se avisa). Con fsTer:
      Ter3:  6 nt más adelante, sigue en el exón 4             → se degrada
      Ter60: 177 nt, exón 6, a 22 nt de su final (< 50)        → escapa
      Ter70: 207 nt, ya en el exón 7 (el último)               → escapa
    """
    fila = vc_fila("p.Ile123fs")
    datos = ("CD3G", "11", fila["PositionVCF"], fila["ReferenceAlleleVCF"], fila["AlternateAlleleVCF"],
             "frameshift")
    estado, nota = nmd(*datos, hgvs_p="p.Ile123fs")
    assert estado == "se_degrada" and "desconocida" in nota
    assert nmd(*datos, hgvs_p="p.Ile123Aspfs*3")[0] == "se_degrada"
    estado, nota = nmd(*datos, hgvs_p="p.Ile123AspfsTer60")
    assert estado == "escapa" and "a 22 nt del final del penúltimo exón" in nota
    estado, nota = nmd(*datos, hgvs_p="p.Ile123AspfsTer70")
    assert estado == "escapa" and "último exón" in nota


def test_no_aplica():
    assert nmd("CD3E", "11", 118313763, "G", "C", "missense") == ("", "")
    assert nmd("CD3E", "11", 118313000, "G", "A") == ("", "")   # intrónica: no está en un exón
    assert nmd("TP53", "17", 7676154, "G", "A") == ("", "")


def vc_fila(hgvs_p):
    conocidas = pd.read_csv("datos/ejemplos/variantes_conocidas.csv", dtype={"Chromosome": str})
    return conocidas[conocidas["hgvs_p"] == hgvs_p].iloc[0]


# ---------------------------------------------------------------------------
# PVS1 en el marco bayesiano
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("fila, esperado", [
    ({"consecuencia": "nonsense", "nmd": "se_degrada"}, "PVS1"),
    ({"consecuencia": "nonsense", "nmd": ""}, "PVS1"),                 # sin datos: completo
    ({"consecuencia": "splicing", "nmd": ""}, "PVS1"),
    # CD3D (171 aa, ITAM 138-166): p.Arg155Ter pierde parte del ITAM → fuerte
    ({"consecuencia": "nonsense", "nmd": "escapa", "gen": "CD3D", "posicion_proteina": 155}, "PVS1_fuerte"),
    # Después del último ITAM y < 10 % de la proteína → moderada
    ({"consecuencia": "nonsense", "nmd": "escapa", "gen": "CD3D", "posicion_proteina": 170}, "PVS1_moderada"),
    # Después del ITAM pero pierde > 10 %: CD3E tiene 207 aa, ITAM hasta 205 → posición 206
    # pierde 1 %: moderada; en CD247 (164 aa, último ITAM hasta 159) posición 160: 3 % → moderada
    ({"consecuencia": "frameshift", "nmd": "escapa", "gen": "CD247", "posicion_proteina": 160}, "PVS1_moderada"),
])
def test_fuerza_de_pvs1(fila, esperado):
    assert ba.evidencia_pvs1(fila)[0] == esperado


def test_conocidas_que_escapan():
    """Las 6 truncantes de ClinVar que escapan del NMD pierden parte de un ITAM: PVS1 fuerte."""
    conocidas = pd.read_csv("datos/ejemplos/variantes_conocidas.csv", keep_default_na=False)
    escapan = conocidas[conocidas["nmd"] == "escapa"]
    assert set(escapan["hgvs_p"]) == {"p.Gln143Ter", "p.Arg155Ter", "p.Lys177fs", "p.Arg153Ter",
                                      "p.Leu152fs", "p.Lys136fs"}
    assert escapan["evidencia_acmg"].str.contains("PVS1_fuerte").all()
    assert (escapan["clase_acmg"] == "VUS").all()
    # Las demás truncantes siguen con PVS1 completo
    truncantes = conocidas[conocidas["consecuencia"].isin(["nonsense", "frameshift"])]
    otras = truncantes[truncantes["nmd"] == "se_degrada"]
    assert otras["evidencia_acmg"].str.contains(r"PVS1 \(").all()


def test_el_reporte_explica_el_nmd():
    fila = {"clase_acmg": "VUS", "evidencia_acmg": "PVS1_fuerte (×18.7)", "prob_posterior": 0.675,
            "nmd": "escapa", "nota_nmd": "stop prematuro en el último exón (exón 5)"}
    assert "escapa del NMD" in reporte.linea_acmg(fila)
