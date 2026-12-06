"""
Pruebas de analisis/reporte.py: lectura del VCF (genotipos, multialélicas,
indels), control de calidad y prioridad. Al final, un VCF completo con los
casos límite de la auditoría pasa por generar_reporte().
"""

import pandas as pd
import pytest

import reporte


# ---------------------------------------------------------------------------
# Alelos y genotipos
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("entrada, esperado", [
    ((100, "G", "A"), (100, "G", "A")),        # SNV: no cambia
    ((100, "C", "CT"), (100, "C", "CT")),      # inserción ya mínima
    ((100, "CT", "CTT"), (100, "C", "CT")),    # sale así al separar REF=CT ALT=C,CTT
    ((100, "GTT", "GT"), (100, "GT", "G")),    # deleción con base final repetida
    ((100, "AG", "AC"), (101, "G", "C")),      # SNV escrita con una base de más al inicio
])
def test_recortar_alelos(entrada, esperado):
    assert reporte.recortar_alelos(*entrada) == esperado


@pytest.mark.parametrize("genotipo, indice_alelo, copias", [
    ("0/1", 1, 1),
    ("1/1", 1, 2),
    ("1|1", 1, 2),     # genotipo en fase
    ("0/0", 1, 0),
    ("0/2", 1, 0),     # el paciente NO tiene el primer ALT (error corregido)
    ("0/2", 2, 1),
    ("1/2", 1, 1),
    ("1/2", 2, 1),
    ("./.", 1, None),  # sin leer
    (None, 1, None),   # VCF sin muestra
])
def test_copias_del_alelo(genotipo, indice_alelo, copias):
    assert reporte.copias_del_alelo(genotipo, indice_alelo) == copias


@pytest.mark.parametrize("genotipo, copias, esperada", [
    ("0/1", 1, "heterocigota"),
    ("1/1", 2, "homocigota"),
    ("1/2", 1, "heterocigota"),
    ("1", 1, "hemicigota"),
    ("./.", None, "desconocida"),
])
def test_cigosidad(genotipo, copias, esperada):
    fila = pd.Series({"genotipo": genotipo, "copias_alt": copias})
    assert reporte.cigosidad(fila) == esperada


# ---------------------------------------------------------------------------
# Control de calidad
# ---------------------------------------------------------------------------
def fila_calidad(filtro="PASS", calidad=50.0, profundidad=30):
    return pd.Series({"filtro_vcf": filtro, "calidad": calidad, "profundidad": profundidad})


def test_calidad_buena_pasa():
    assert reporte.revisar_calidad(fila_calidad()) == "PASA"


def test_calidad_baja_no_pasa():
    resultado = reporte.revisar_calidad(fila_calidad(filtro="LowQual", calidad=9, profundidad=4))
    assert "LowQual" in resultado and "QUAL 9" in resultado and "DP 4" in resultado


@pytest.mark.parametrize("calidad, profundidad, falta", [
    (None, 30, "QUAL"),
    (50.0, None, "DP"),
    (None, None, "QUAL y DP"),
])
def test_sin_datos_de_calidad_no_pasa(calidad, profundidad, falta):
    # Antes, si faltaba QUAL o DP, la variante pasaba el filtro
    resultado = reporte.revisar_calidad(fila_calidad(calidad=calidad, profundidad=profundidad))
    assert resultado.startswith(f"sin datos de calidad (falta {falta})")


# ---------------------------------------------------------------------------
# Prioridad
# ---------------------------------------------------------------------------
def fila_prioridad(**cambios):
    fila = {"calidad_ok": "PASA", "gen": "CD3E", "en_clinvar": True, "grupo": "VUS",
            "consecuencia": "missense", "regiones": "", "nucleo_ITAM": "",
            "conservada": "", "cons_iguales": None, "cons_comparables": None}
    fila.update(cambios)
    return pd.Series(fila)


@pytest.mark.parametrize("cambios, esperada", [
    ({"calidad_ok": "QUAL 9 < 20"}, "No evaluable"),
    ({"gen": None}, "Fuera de los genes"),
    ({"en_clinvar": False}, "Media"),
    ({"grupo": "Patogenica"}, "Alta"),
    ({"nucleo_ITAM": "Y1"}, "Alta"),
    ({"grupo": "Benigna", "consecuencia": "sinonima"}, "Baja"),
    ({"consecuencia": "frameshift"}, "Alta"),
    ({"consecuencia": "missense", "regiones": "ITAM"}, "Media"),
    ({"consecuencia": "perdida_stop"}, "Media"),
    ({"consecuencia": "intronica"}, "Baja"),
    ({"consecuencia": "region_splicing"}, "Media"),
    ({"consecuencia": "solo_genomica"}, "Media"),
])
def test_prioridad(cambios, esperada):
    prioridad, _motivo = reporte.prioridad(fila_prioridad(**cambios))
    assert prioridad == esperada


CONSERVADA = {"conservada": "si", "cons_iguales": 6, "cons_comparables": 6}
NO_CONSERVADA = {"conservada": "no", "cons_iguales": 2, "cons_comparables": 6}


@pytest.mark.parametrize("cambios, esperada", [
    ({"regiones": "citoplasmatico;ITAM", **CONSERVADA}, "Alta"),
    ({"regiones": "helice", **CONSERVADA}, "Alta"),            # transmembrana
    ({"regiones": "extracelular;Ig-like", **CONSERVADA}, "Alta"),
    ({"regiones": "peptido_senal", **CONSERVADA}, "Media"),    # clave, pero no sube por conservación
    ({"regiones": "citoplasmatico", **CONSERVADA}, "Media"),
    ({"regiones": "citoplasmatico;ITAM", **NO_CONSERVADA}, "Media"),   # no baja
    ({"regiones": "citoplasmatico;ITAM", "conservada": "pocas_especies"}, "Media"),
    ({"regiones": "citoplasmatico;ITAM", "grupo": "Benigna", **CONSERVADA}, "Baja"),
    ({"regiones": "citoplasmatico;ITAM", "grupo": "Patogenica", **NO_CONSERVADA}, "Alta"),
])
def test_prioridad_con_conservacion(cambios, esperada):
    prioridad, _motivo = reporte.prioridad(fila_prioridad(**cambios))
    assert prioridad == esperada


def test_motivo_dice_la_conservacion():
    _prioridad, motivo = reporte.prioridad(fila_prioridad(regiones="ITAM", **CONSERVADA))
    assert "posición conservada (idéntico en 6/6 especies)" in motivo


def test_nucleo_gana_a_benigna():
    # Una variante del núcleo del ITAM se revisa aunque ClinVar la diga benigna
    prioridad, motivo = reporte.prioridad(fila_prioridad(grupo="Benigna", nucleo_ITAM="L1"))
    assert prioridad == "Alta" and "L/I" in motivo


# ---------------------------------------------------------------------------
# Un VCF completo con los casos límite (variantes reales de ClinVar)
# ---------------------------------------------------------------------------
VCF_CASOS_LIMITE = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPACIENTE
chr11\t118313876\tmulti_0/2\tT\tG,C\t50\tPASS\t.\tGT:DP\t0/2:30
chr11\t118313852\tref_0/0\tG\tA\t50\tPASS\t.\tGT:DP\t0/0:30
chr11\t118353524\tindel_1/2\tCT\tC,CTT\t50\tPASS\t.\tGT:DP\t1/2:30
chr11\t118339837\tsin_QUAL\tG\tT\t.\tPASS\t.\tGT:DP\t0/1:30
chr11\t118339223\tsin_DP\tA\tG\t50\tPASS\t.\tGT\t1/1
"""


@pytest.fixture
def reporte_casos_limite(tmp_path):
    ruta = tmp_path / "casos_limite.vcf"
    ruta.write_text(VCF_CASOS_LIMITE)
    return reporte.generar_reporte(ruta).set_index(["id", "alt"])


def test_se_descartan_los_alelos_que_el_paciente_no_tiene(reporte_casos_limite):
    # El 0/0 entero y el ALT G del 0/2
    assert reporte_casos_limite.attrs["descartadas"] == 2
    assert "ref_0/0" not in reporte_casos_limite.index.get_level_values("id")
    assert ("multi_0/2", "G") not in reporte_casos_limite.index


def test_multialelica_0_2_conserva_el_segundo_alt(reporte_casos_limite):
    variante = reporte_casos_limite.loc[("multi_0/2", "C")]
    assert variante["cigosidad"] == "heterocigota"
    assert variante["hgvs_c"] == "c.520+2T>C"        # está en ClinVar
    assert variante["prioridad"] == "Alta"           # patogénica


def test_indel_multialelica_coincide_con_clinvar(reporte_casos_limite):
    # CT>CTT se recorta a C>CT, que es como lo escribe ClinVar
    variante = reporte_casos_limite.loc[("indel_1/2", "CT")]
    assert variante["ref"] == "C"
    assert bool(variante["en_clinvar"])
    assert variante["cigosidad"] == "heterocigota"


@pytest.mark.parametrize("ident", ["sin_QUAL", "sin_DP"])
def test_sin_datos_de_calidad_queda_no_evaluable(reporte_casos_limite, ident):
    variante = reporte_casos_limite.xs(ident, level="id").iloc[0]
    assert variante["prioridad"] == "No evaluable"


def test_paciente_de_prueba():
    # El VCF de ejemplo del repositorio: 9 variantes, ninguna descartada
    tabla = reporte.generar_reporte("datos/ejemplos/paciente_prueba.vcf")
    assert len(tabla) == 9
    assert tabla.attrs["descartadas"] == 0
    assert (tabla["prioridad"] == "Alta").sum() == 4
    assert set(tabla.loc[tabla["prioridad"] == "Alta", "hgvs_p"].dropna()) == {
        "p.Leu152Pro", "p.Tyr188Cys", "p.Tyr171Ter"}


# ---------------------------------------------------------------------------
# Validación ciega con los controles de ClinVar (idea de Bioinformática):
# se oculta la clasificación y se mira si las reglas solas separan
# las patogénicas de las benignas.
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def prioridad_ciega():
    tabla = pd.read_csv(reporte.VARIANTES_CONOCIDAS, keep_default_na=False, na_values=[""])
    tabla = tabla[tabla["grupo"].isin(["Patogenica", "Benigna"])].copy()
    tabla["conservada"] = tabla["conservada"].fillna("")
    tabla["nucleo_ITAM"] = tabla["nucleo_ITAM"].fillna("")
    tabla["calidad_ok"], tabla["en_clinvar"] = "PASA", True
    clasificacion_real = tabla["grupo"].copy()
    tabla["grupo"] = "VUS"   # aquí se oculta
    prioridades = tabla.apply(lambda fila: reporte.prioridad(fila)[0], axis=1)
    return pd.crosstab(clasificacion_real, prioridades)


def test_ninguna_patogenica_queda_en_baja(prioridad_ciega):
    assert prioridad_ciega.loc["Patogenica"].get("Baja", 0) == 0


def test_ninguna_benigna_sube_a_alta(prioridad_ciega):
    assert prioridad_ciega.loc["Benigna"].get("Alta", 0) == 0


# ---------------------------------------------------------------------------
# Enfermedad del gen y herencia (autosómica recesiva en los 4 genes)
# ---------------------------------------------------------------------------
RECESIVA = pd.Series({"Enfermedad_asociada": "Immunodeficiency 18 (IMD18)",
                      "Herencia": "Autosómica recesiva"})


def variantes_del_gen(*variantes):
    """Cada variante: (prioridad, cigosidad)."""
    return pd.DataFrame([{"prioridad": p, "cigosidad": c, "hgvs_p": f"p.Var{i}",
                          "hgvs_c": None, "cromosoma": "11", "posicion": i}
                         for i, (p, c) in enumerate(variantes, start=1)])


@pytest.mark.parametrize("variantes, estado", [
    ([("Alta", "homocigota")], "compatible"),
    ([("Alta", "heterocigota"), ("Alta", "heterocigota")], "posible_compuesto"),
    ([("Alta", "heterocigota"), ("Media", "heterocigota")], "portador_revisar"),
    ([("Alta", "heterocigota"), ("Baja", "heterocigota")], "portador"),
    ([("Alta", "heterocigota")], "portador"),
    ([("Alta", "desconocida")], "desconocida"),
    ([("Media", "homocigota"), ("Baja", "heterocigota")], "sin_alta"),
])
def test_interpretar_gen(variantes, estado):
    assert reporte.interpretar_gen(variantes_del_gen(*variantes), RECESIVA)[0] == estado


def test_herencia_no_recesiva_se_interpreta_a_mano():
    dominante = RECESIVA.copy()
    dominante["Herencia"] = "Autosómica dominante"
    grupo = variantes_del_gen(("Alta", "heterocigota"))
    assert reporte.interpretar_gen(grupo, dominante)[0] == "otra_herencia"


def test_tabla_de_enfermedades():
    enfermedades = reporte.leer_enfermedades()
    assert set(enfermedades) == {"CD3D", "CD3E", "CD3G", "CD247"}
    assert enfermedades["CD3E"]["OMIM"] == "615615"
    assert all("recesiva" in e["Herencia"].lower() for e in enfermedades.values())


def test_interpretacion_del_paciente_de_prueba():
    tabla = reporte.generar_reporte("datos/ejemplos/paciente_prueba.vcf")
    resumen = tabla.attrs["resumen_genes"].set_index("gen")["interpretacion"]
    assert resumen["CD3G"] == "Compatible con la enfermedad"             # p.Tyr171Ter homocigota
    assert resumen["CD3E"].startswith("Posible heterocigoto compuesto")  # dos Alta heterocigotas
    assert resumen["CD3D"].startswith("Portador")                        # una Alta + una Media
    # La nota solo va en las variantes de prioridad Alta
    assert (tabla["nota_herencia"] != "").sum() == 4
    assert (tabla.loc[tabla["prioridad"] != "Alta", "nota_herencia"] == "").all()


# ---------------------------------------------------------------------------
# Textos del reporte (revisión del 6 de diciembre)
# ---------------------------------------------------------------------------
def test_motivo_usa_la_clase_exacta_de_clinvar():
    fila = {"ClinicalSignificance": "Likely pathogenic"}
    assert reporte.clase_clinvar(fila) == "probablemente patogénica"
    assert reporte.clase_clinvar({"ClinicalSignificance": "Pathogenic"}) == "patogénica"


def test_ref_distinta_de_grch38():
    assert reporte.ref_no_coincide({"ref": "C", "ref_genoma": "G"})
    assert not reporte.ref_no_coincide({"ref": "G", "ref_genoma": "G"})
    assert not reporte.ref_no_coincide({"ref": "G", "ref_genoma": ""})   # sin datos


def test_titulo_fuera_del_panel():
    assert reporte.titulo_gen({"gen": pd.NA}) == "Fuera del panel"
    assert reporte.titulo_gen({"gen": "CD3E"}) == "CD3E"


@pytest.mark.parametrize("iguales, comparables, conservada, esperado", [
    (6, 6, "si", "conservada"),
    (5, 6, "no", "casi conservada"),       # CD3D p.Thr115: I en Xenopus
    (4, 6, "no", "no conservada"),
    (1, 2, "pocas_especies", "pocas especies comparables"),
])
def test_nombre_conservacion(iguales, comparables, conservada, esperado):
    v = {"cons_iguales": iguales, "cons_comparables": comparables, "conservada": conservada}
    assert reporte.nombre_conservacion(v).startswith(esperado)
