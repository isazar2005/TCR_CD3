"""
Pruebas de la ubicación de las variantes respecto a los exones MANE
(variantes_conocidas.ubicar_en_transcrito) y de su efecto en la consecuencia y la
prioridad. Las coordenadas de los casos son las de ClinVar (columnas del VCF).
"""

import re

import pandas as pd
import pytest

import reporte
import variantes_conocidas as vc

ENTREGA = "Proyecto_Bioinfo/Carpetas_Datos_Generados/Proyecto_Bioinfo/results/entrega/"


# ---------------------------------------------------------------------------
# Bases que cambian (forma del VCF)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("posicion, ref, alt, esperado", [
    (100, "G", "A", (100, 100, False)),            # SNV
    (100, "GTCA", "G", (101, 103, False)),         # deleción: sin la base ancla
    (100, "C", "CT", (100, 101, True)),            # inserción: las 2 bases vecinas
    (100, "CAT", "CGT", (101, 101, False)),        # se recorta también el final
])
def test_bases_afectadas(posicion, ref, alt, esperado):
    assert vc.bases_afectadas(posicion, ref, alt) == esperado


# ---------------------------------------------------------------------------
# Casos de ClinVar
# ---------------------------------------------------------------------------
def test_cd3d_c274_mas_5_region_de_splicing():
    """CD3D está en la hebra -: el donador +5 queda a la IZQUIERDA del exón 2."""
    categoria, detalle, cruza = vc.ubicar_en_transcrito("11", 118340370, "C", "T", "CD3D")
    assert (categoria, detalle, cruza) == ("region_splicing", "exón 2, donador +5", False)
    assert vc.consecuencia("c.274+5G>A", None, categoria) == "region_splicing"


def test_cd3g_c70_79_mas_5del_cruza_el_borde():
    categoria, detalle, cruza = vc.ubicar_en_transcrito(
        "11", 118349039, "AGTCAATCAAAGGTAG", "A", "CD3G")
    assert categoria == "sitio_canonico" and cruza
    assert "donador +1" in detalle
    assert vc.consecuencia("c.70_79+5del", None, categoria) == "splicing"


def test_delecion_de_17_pb_solo_genomica_es_splicing():
    """NC_000011.10:g.118349744_118349760del: antes solo_genomica (Media)."""
    categoria, detalle, cruza = vc.ubicar_en_transcrito(
        "chr11", 118349740, "CAGGAAACCACTTGGTTA", "C", "CD3G")   # con o sin "chr"
    assert categoria == "sitio_canonico" and cruza
    assert "exón 3, aceptor -2" in detalle
    assert vc.consecuencia(None, None, categoria) == "splicing"


def test_cd247_gln101ter_sigue_siendo_nonsense():
    """Primera base del exón 5: manda el cambio en la proteína."""
    categoria, detalle, _ = vc.ubicar_en_transcrito("1", 167435434, "G", "A", "CD247")
    assert categoria == "borde_exon"
    assert detalle == "exón 5, base 1 del exón, lado aceptor"
    assert vc.consecuencia("c.301C>T", "p.Gln101Ter", categoria) == "nonsense"


def test_antes_del_exon_1_no_es_splicing():
    """CD3E c.-112G>A está 6 pb antes del exón 1: promotor, no un aceptor."""
    categoria, detalle, _ = vc.ubicar_en_transcrito("11", 118304724, "G", "A", "CD3E")
    assert (categoria, detalle) == ("upstream", "6 pb antes del exón 1")


@pytest.mark.parametrize("ancla, esperado", [
    (118312866, "borde_exon"),       # entre la última base del exón 6 y el +1: GT entero
    (118312867, "sitio_canonico"),   # entre el +1 y el +2: rompe el GT
    (118312869, "region_splicing"),  # entre el +3 y el +4
])
def test_inserciones(ancla, esperado):
    """CD3E (hebra +), el exón 6 termina en 118312866."""
    assert vc.ubicar_en_transcrito("11", ancla, "A", "AT", "CD3E")[0] == esperado


def test_ventana_de_region_de_splicing():
    """Nuestra ventana: donador +3 a +6 y aceptor -3. +7 y -4 ya son intrónicas."""
    fin_exon_6, inicio_exon_7 = 118312866, 118313707   # CD3E, hebra +
    ubicar = lambda posicion: vc.ubicar_en_transcrito("11", posicion, "A", "G", "CD3E")[0]
    assert [ubicar(fin_exon_6 + k) for k in (2, 3, 6, 7)] == [
        "sitio_canonico", "region_splicing", "region_splicing", "intronica"]
    assert [ubicar(inicio_exon_7 - k) for k in (2, 3, 4)] == [
        "sitio_canonico", "region_splicing", "intronica"]


def test_fuera_de_los_genes():
    assert vc.ubicar_en_transcrito("11", 1000, "A", "G", "CD3E")[0] == "upstream"
    assert vc.ubicar_en_transcrito("1", 118340370, "C", "T", "CD3D") == ("", "", False)   # otro cromosoma
    assert vc.ubicar_en_transcrito("11", "na", "na", "na", "CD3D") == ("", "", False)


# ---------------------------------------------------------------------------
# Prioridad
# ---------------------------------------------------------------------------
def fila(**datos):
    base = {"calidad_ok": "PASA", "gen": "CD3D", "ref": "C", "en_clinvar": True, "grupo": "VUS",
            "consecuencia": "", "regiones": "", "nucleo_ITAM": "", "conservada": "",
            "splicing_mane": "", "posicion_splicing": ""}
    return {**base, **datos}


def test_prioridad_region_de_splicing_es_media():
    nivel, motivo = reporte.prioridad(fila(consecuencia="region_splicing",
                                           splicing_mane="region_splicing",
                                           posicion_splicing="exón 2, donador +5"))
    assert nivel == "Media"
    assert "exón 2, donador +5" in motivo and "puede afectar el splicing" in motivo


def test_nota_de_borde_en_una_missense():
    nivel, motivo = reporte.prioridad(fila(consecuencia="missense", splicing_mane="borde_exon",
                                           posicion_splicing="exón 5, base 1 del exón, lado donador"))
    assert nivel == "Media"   # la nota no cambia la prioridad
    assert "junto a un borde de splicing" in motivo


def test_fuera_del_transcrito_es_baja():
    nivel, _ = reporte.prioridad(fila(consecuencia="upstream", splicing_mane="upstream",
                                      posicion_splicing="108 pb antes del exón 1"))
    assert nivel == "Baja"


@pytest.mark.parametrize("ubicacion, esperado", [
    ("sitio_canonico", "Alta"), ("region_splicing", "Media"), ("intronica", "Baja"),
    ("upstream", "Baja"), ("exonica", "Media"),
])
def test_sin_clinvar_ni_vep_se_usa_la_ubicacion(ubicacion, esperado):
    nivel, _ = reporte.prioridad(fila(en_clinvar=False, gen="CD3E", splicing_mane=ubicacion))
    assert nivel == esperado


# ---------------------------------------------------------------------------
# Con todo ClinVar
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def conocidas():
    return pd.read_csv("datos/ejemplos/variantes_conocidas.csv", keep_default_na=False,
                       na_values=[""], dtype={"VariationID": str})


def test_sin_solo_genomica_en_intrones(conocidas):
    """Las 6 solo_genomica de antes: 5 en el promotor (upstream) y la deleción de 17 pb."""
    assert (conocidas["consecuencia"] == "solo_genomica").sum() == 0
    del_17 = conocidas[conocidas["nombre_clinvar"].str.contains("118349744_118349760del")].iloc[0]
    assert del_17["consecuencia"] == "splicing"


def test_validacion_ciega_con_splicing(conocidas):
    """
    Se oculta la clasificación de ClinVar de las 68 patogénicas y las 500 benignas:
    ninguna patogénica queda en Baja ni ninguna benigna sube a Alta, y la deleción de
    17 pb (antes Media por ser solo_genomica) ahora es Alta.
    """
    tabla = conocidas[conocidas["grupo"].isin(["Patogenica", "Benigna"])].copy()
    for columna in ("conservada", "nucleo_ITAM", "splicing_mane", "posicion_splicing"):
        tabla[columna] = tabla[columna].fillna("")
    tabla["calidad_ok"], tabla["en_clinvar"] = "PASA", True
    real = tabla["grupo"].copy()
    tabla["grupo"] = "VUS"   # aquí se oculta
    tabla["prioridad"] = tabla.apply(lambda f: reporte.prioridad(f)[0], axis=1)
    resultado = pd.crosstab(real, tabla["prioridad"])
    assert resultado.loc["Patogenica"].get("Baja", 0) == 0
    assert resultado.loc["Benigna"].get("Alta", 0) == 0
    del_17 = tabla["nombre_clinvar"].str.contains("118349744_118349760del")
    assert (tabla.loc[del_17, "prioridad"] == "Alta").all()
    splicing = tabla["splicing_mane"].isin(["sitio_canonico", "region_splicing"]) & (real == "Patogenica")
    assert (tabla.loc[splicing, "prioridad"] != "Baja").all()


def test_coincide_con_bioinformatica(conocidas):
    """
    Contra clasificar_splicing_mane_1.py (68 patogénicas y 500 benignas). Solo hay 2
    tipos de diferencia, ambos esperados:
      - su region_splicing llega a donador +8 y aceptor -8; la nuestra a +6 y -3
      - CD3E c.-112G>A: su script marca un "aceptor" antes del exón 1 (es el promotor)
    """
    suyas = pd.concat([
        pd.read_csv(ENTREGA + "variantes_patogenicas_clasificadas_splicing_MANE.tsv", sep="\t",
                    dtype=str, keep_default_na=False),
        pd.read_csv(ENTREGA + "variantes_benignas_splicing_MANE.tsv", sep="\t",
                    dtype=str, keep_default_na=False)])
    unidas = suyas.merge(conocidas, on="VariationID")
    assert len(unidas) == 568
    equivalente = {"exonica": "no_aplica", "borde_exon": "region_splicing",
                   "intronica": "intronica_profunda", "upstream": "no_asignable",
                   "downstream": "no_asignable"}
    nuestra = unidas["splicing_mane"].map(lambda c: equivalente.get(c, c))
    distintas = unidas[nuestra != unidas["Clasificacion_splicing"]]

    ventana_mas_ancha = (distintas["splicing_mane"] == "intronica") & distintas[
        "Posicion_splicing"].str.contains(r"donor:\+[78]|acceptor:-[4-8]")
    promotor = distintas["nombre_clinvar"].str.contains(re.escape("c.-112G>A"))
    assert (ventana_mas_ancha | promotor).all()
    assert ventana_mas_ancha.sum() == 66 and promotor.sum() == 1
    assert (distintas["grupo"] == "Benigna").all()   # ninguna patogénica cambia
