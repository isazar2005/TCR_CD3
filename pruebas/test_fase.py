"""
Pruebas de la fase de las variantes (genotipos con "|" y bloque PS, como los da
Clair3/WhatsHap con lecturas largas) y de su uso en la interpretación por gen.
"""

import pandas as pd
import pytest

import reporte

RECESIVA = pd.Series({"Enfermedad_asociada": "Immunodeficiency 18 (IMD18)",
                      "Herencia": "Autosómica recesiva"})


@pytest.mark.parametrize("gt, indice, bloque, esperado", [
    ("0|1", 1, "100", (2, "100")),
    ("1|0", 1, "100", (1, "100")),
    ("0|1", 1, None, (2, "sin_PS")),    # sin PS: todos los genotipos en fase son un bloque
    ("0|1", 1, ".", (2, "sin_PS")),
    ("0/1", 1, "100", (None, "")),      # "/": no está en fase
    ("1|1", 1, "100", (None, "")),      # homocigota: no hace falta fase
    ("1|2", 1, "100", (1, "100")),      # multialélica: cada ALT en una copia
    ("1|2", 2, "100", (2, "100")),
    (None, 1, "100", (None, "")),
])
def test_fase_del_alelo(gt, indice, bloque, esperado):
    assert reporte.fase_del_alelo(gt, indice, bloque) == esperado


def variante(prioridad, copia=None, bloque="", nombre="p.Var"):
    return {"prioridad": prioridad, "cigosidad": "heterocigota", "hgvs_p": nombre, "hgvs_c": None,
            "cromosoma": "11", "posicion": 1, "copia": copia, "bloque_fase": bloque}


def interpretar(*variantes):
    return reporte.interpretar_gen(pd.DataFrame(list(variantes)), RECESIVA)


def test_relacion_de_fase():
    a, b = pd.Series(variante("Alta", 1, "7")), pd.Series(variante("Alta", 2, "7"))
    assert reporte.relacion_de_fase(a, b) == "trans"
    assert reporte.relacion_de_fase(a, a) == "cis"
    assert reporte.relacion_de_fase(a, pd.Series(variante("Alta", 2, "8"))) == ""   # otro bloque
    assert reporte.relacion_de_fase(a, pd.Series(variante("Alta"))) == ""           # sin fase


def test_dos_alta_en_trans_es_compatible():
    estado, explicacion = interpretar(variante("Alta", 1, "7"), variante("Alta", 2, "7"))
    assert estado == "compatible" and "copias distintas" in explicacion


def test_dos_alta_en_cis_es_portador():
    estado, explicacion = interpretar(variante("Alta", 1, "7"), variante("Alta", 1, "7"))
    assert estado == "portador" and "MISMA copia" in explicacion


def test_bloques_distintos_no_se_decide():
    estado, explicacion = interpretar(variante("Alta", 1, "7"), variante("Alta", 2, "8"))
    assert estado == "posible_compuesto" and "bloques distintos" in explicacion


def test_tres_alta_con_un_par_en_trans():
    estado, _ = interpretar(variante("Alta", 1, "7"), variante("Alta", 1, "7"), variante("Alta", 2, "7"))
    assert estado == "compatible"


def test_media_en_la_misma_copia_que_la_alta():
    estado, explicacion = interpretar(variante("Alta", 1, "7"), variante("Media", 1, "7"))
    assert estado == "portador" and "MISMA copia" in explicacion


def test_media_en_la_otra_copia():
    estado, explicacion = interpretar(variante("Alta", 1, "7"), variante("Media", 2, "7"))
    assert estado == "portador_revisar" and "OTRA copia" in explicacion


def test_sin_fase_queda_como_antes():
    assert interpretar(variante("Alta"), variante("Alta"))[0] == "posible_compuesto"
    assert interpretar(variante("Alta"), variante("Media"))[0] == "portador_revisar"


def test_paciente_simulado_con_fase():
    tabla = reporte.generar_reporte("datos/ejemplos/paciente_fase.vcf")
    assert tabla["copia"].notna().all()
    resumen = tabla.attrs["resumen_genes"].set_index("gen")["interpretacion"]
    assert resumen["CD3E"] == "Compatible con la enfermedad"                 # trans
    assert resumen["CD3G"] == "Portador"                                     # dos Alta en cis
    assert resumen["CD3D"] == "Portador"                                     # Media en cis
    assert resumen["CD247"].startswith("Posible heterocigoto compuesto")     # bloques distintos


def test_el_reporte_muestra_la_fase(tmp_path):
    tabla = reporte.generar_reporte("datos/ejemplos/paciente_fase.vcf")
    ruta = tmp_path / "reporte.md"
    reporte.escribir_markdown(tabla, ruta, "paciente_fase.vcf")
    assert "- **Fase:** copia 2 del cromosoma (bloque de fase 118313000)" in ruta.read_text()


def test_paciente_sin_fase_no_muestra_la_linea(tmp_path):
    tabla = reporte.generar_reporte("datos/ejemplos/paciente_prueba.vcf")
    ruta = tmp_path / "reporte.md"
    reporte.escribir_markdown(tabla, ruta, "paciente_prueba.vcf")
    assert "**Fase:**" not in ruta.read_text()
