"""Pruebas de la secuencia de GRCh38 guardada (analisis/referencia.py)."""

import referencia


def test_coincide_con_las_930_de_clinvar():
    iguales, fuera, total = referencia.comprobar()
    assert total == 930 and iguales == 930 and fuera == 0


def test_bases_conocidas():
    # CD3D c.274+5G>A: hebra -, así que en la hebra + del genoma la base es C
    assert referencia.base_de_referencia("11", 118340370) == "C"
    assert referencia.base_de_referencia("chr11", 118340370) == "C"   # con o sin "chr"
    # Inicio de la deleción de 17 pb de CD3G (REF de 18 bases con la ancla)
    assert referencia.ref_del_genoma("11", 118349740, "CAGGAAACCACTTGGTTA") == "CAGGAAACCACTTGGTTA"


def test_fuera_de_las_regiones():
    assert referencia.base_de_referencia("11", 1000) == ""
    assert referencia.base_de_referencia("17", 7676154) == ""   # TP53, no está guardado
    assert referencia.ref_del_genoma("11", 118340370, None) == ""


def test_regiones_con_margen():
    regiones = {c: (i, f) for c, i, f in referencia.regiones_a_descargar()}
    assert regiones["11"] == (118304730 - 5000, 118355161 + 5000)
    assert regiones["1"] == (167430640 - 5000, 167518529 + 5000)
