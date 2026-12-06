"""
Pruebas de analisis/variantes_conocidas.py: cómo se lee la nomenclatura HGVS,
cómo se agrupa ClinVar y si el núcleo del ITAM sale en las posiciones correctas.
"""

import pandas as pd
import pytest

import variantes_conocidas as vc


# ---------------------------------------------------------------------------
# consecuencia(): el tipo de cambio a partir de c. y p.
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("hgvs_c, hgvs_p, esperada", [
    # Pérdida del inicio: SOLO la metionina 1 (error corregido en la auditoría)
    ("c.1A>G", "p.Met1Val", "perdida_inicio"),
    ("c.2T>C", "p.Met1?", "perdida_inicio"),
    ("c.356T>C", "p.Met119Thr", "missense"),
    ("c.474G>A", "p.Met158Ile", "missense"),
    ("c.367A>C", "p.Met123Leu", "missense"),
    # Cambios en la proteína
    ("c.563A>G", "p.Tyr188Cys", "missense"),
    ("c.520C>T", "p.Arg174Ter", "nonsense"),
    ("c.454del", "p.Leu152fs", "frameshift"),
    ("c.623A>C", "p.Ter208GlnextTer5", "perdida_stop"),
    ("c.498G>A", "p.Ala166=", "sinonima"),
    ("c.100_102del", "p.Lys34del", "inframe_indel"),
    # Sin cambio en la proteína: se mira el ADN
    ("c.520+2T>C", None, "splicing"),
    ("c.81-1G>A", None, "splicing"),
    ("c.520+12G>A", None, "intronica"),   # +12 no es +1 ni +2
    # Región consenso de splicing: donador +3 a +6, aceptor -3
    ("c.274+5G>A", None, "region_splicing"),   # patogénica en ClinVar (CD3D)
    ("c.79+3A>G", None, "region_splicing"),
    ("c.55+6G>C", None, "region_splicing"),
    ("c.220-3T>C", None, "region_splicing"),
    ("c.450+7G>A", None, "intronica"),         # +7: fuera del consenso
    ("c.353-4A>G", None, "intronica"),         # -4: fuera del consenso
    # Rangos
    ("c.70_79+5del", None, "splicing"),        # cruza del exón al intrón (patogénica, CD3G)
    ("c.59-3_59-2del", None, "splicing"),      # incluye el -2
    ("c.394-8_394-5del", None, "intronica"),
    ("c.-15C>T", None, "UTR_5"),
    ("c.*450dup", None, "UTR_3"),
    (None, None, "otra"),
])
def test_consecuencia(hgvs_c, hgvs_p, esperada):
    assert vc.consecuencia(hgvs_c, hgvs_p) == esperada


# ---------------------------------------------------------------------------
# Lectura de ClinVar
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("simbolos, esperado", [
    ("CD3E", "CD3E"),
    ("CD3G;LOC126861358", "CD3G"),   # símbolo múltiple (error corregido)
    ("CD3EAP", None),                # se parece, pero no es uno de los 4 genes
    ("CD247", "CD247"),
])
def test_gen_cd3(simbolos, esperado):
    assert vc.gen_cd3(simbolos) == esperado


def test_separar_nombre():
    partes = vc.separar_nombre("NM_000733.4(CD3E):c.520C>T (p.Arg174Ter)")
    assert partes["transcrito"] == "NM_000733.4"
    assert partes["hgvs_c"] == "c.520C>T"
    assert partes["hgvs_p"] == "p.Arg174Ter"


def test_separar_nombre_sin_proteina():
    partes = vc.separar_nombre("NM_000733.4(CD3E):c.520+2T>C")
    assert partes["hgvs_c"] == "c.520+2T>C"
    assert pd.isna(partes["hgvs_p"])   # pandas guarda el None como NaN


def test_posicion_proteina():
    assert vc.posicion_proteina("p.Tyr188Cys").to_dict() == {"aa_ref": "Tyr", "posicion_proteina": 188}
    assert pd.isna(vc.posicion_proteina(None)["posicion_proteina"])


@pytest.mark.parametrize("significado, grupo", [
    ("Pathogenic", "Patogenica"),
    ("Pathogenic/Likely pathogenic", "Patogenica"),
    ("Likely benign", "Benigna"),
    ("Uncertain significance", "VUS"),
    ("Conflicting classifications of pathogenicity", "Conflicto"),
    ("not provided", "Sin_clasificar"),
])
def test_grupo_clinico(significado, grupo):
    assert vc.grupo_clinico(significado) == grupo


# ---------------------------------------------------------------------------
# Núcleo del ITAM con los datos reales (regiones.csv + FASTA canónicos)
# ---------------------------------------------------------------------------
NUCLEO_ESPERADO = {   # la tabla de CLAUDE.md
    "CD3E": {188: "Y1", 191: "I1", 199: "Y2", 202: "L2"},
    "CD3D": {149: "Y1", 152: "L1", 160: "Y2", 163: "L2"},
    "CD3G": {160: "Y1", 163: "L1", 171: "Y2", 174: "L2"},
    "CD247": {72: "Y1", 75: "L1", 83: "Y2", 86: "L2",
              111: "Y1", 114: "L1", 123: "Y2", 126: "I2",
              142: "Y1", 145: "L1", 153: "Y2", 156: "L2"},
}


@pytest.fixture(scope="module")
def regiones_y_secuencias():
    regiones = pd.read_csv(vc.REGIONES)
    secuencias, _ = vc.leer_secuencias(regiones)
    return regiones, secuencias


def test_nucleo_itam_coincide_con_la_tabla(regiones_y_secuencias):
    regiones, secuencias = regiones_y_secuencias
    assert vc.nucleo_itam(regiones, secuencias) == NUCLEO_ESPERADO


def test_y64_de_cd247_no_es_del_nucleo(regiones_y_secuencias):
    # La Y64 cae dentro del rango del primer ITAM, pero no sigue el patrón YxxL/I
    regiones, secuencias = regiones_y_secuencias
    assert 64 not in vc.nucleo_itam(regiones, secuencias)["CD247"]


def test_sinonima_no_se_marca_en_el_nucleo():
    nucleo = {"CD3E": {188: "Y1"}}
    cambia = {"GeneSymbol": "CD3E", "posicion_proteina": 188, "hgvs_p": "p.Tyr188Cys"}
    sinonima = {"GeneSymbol": "CD3E", "posicion_proteina": 188, "hgvs_p": "p.Tyr188="}
    assert vc.marcar_nucleo(cambia, nucleo) == "Y1"
    assert vc.marcar_nucleo(sinonima, nucleo) == ""


def test_revisar_fasta(regiones_y_secuencias):
    _, secuencias = regiones_y_secuencias
    bien = {"GeneSymbol": "CD3E", "posicion_proteina": 188, "aa_ref": "Tyr"}
    mal = {"GeneSymbol": "CD3E", "posicion_proteina": 188, "aa_ref": "Gly"}
    assert vc.revisar_fasta(bien, secuencias) == "ok"
    assert vc.revisar_fasta(mal, secuencias) == "NO_COINCIDE"


# ---------------------------------------------------------------------------
# Regla de posición conservada: todas las comparables iguales y ≥ 5 de 6
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("iguales, comparables, esperada", [
    (6, 6, "si"),
    (5, 5, "si"),               # un hueco: todavía se decide
    (5, 6, "no"),               # una especie distinta basta
    (2, 6, "no"),               # como CD247 p.Gln70 (patogénica)
    (4, 4, "pocas_especies"),   # dos huecos: no se decide
    (None, None, ""),           # sin datos de conservación
])
def test_posicion_conservada(iguales, comparables, esperada):
    fila = pd.Series({"cons_iguales": iguales, "cons_comparables": comparables})
    assert vc.posicion_conservada(fila) == esperada


def test_ninguna_patogenica_missense_es_conservada():
    # Recordatorio de por qué la conservación solo SUBE la prioridad
    tabla = pd.read_csv("datos/ejemplos/variantes_conocidas.csv", keep_default_na=False)
    patogenicas = tabla[(tabla["consecuencia"] == "missense") & (tabla["grupo"] == "Patogenica")]
    assert len(patogenicas) == 3
    assert set(patogenicas["conservada"]) == {"no"}
