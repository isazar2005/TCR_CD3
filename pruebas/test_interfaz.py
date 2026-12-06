"""
Prueba de la interfaz (interfaz/app.py): corre la app sin abrir el navegador,
con el probador de Streamlit (AppTest), y revisa que ninguna pestaña falle.

No revisa cómo se ve (eso se mira a mano en el navegador), solo que el código
de cada sección corre de principio a fin sin errores.
"""

import pytest
from streamlit.testing.v1 import AppTest

from conftest import CARPETA_PRINCIPAL

# AppTest busca las rutas relativas desde este archivo: se le da la ruta completa
APP = str(CARPETA_PRINCIPAL / "interfaz" / "app.py")


@pytest.fixture(scope="module")
def app():
    # La app corre una vez para las pruebas que la comparten (tarda unos segundos).
    # Este fixture se crea antes del cambio de carpeta de conftest.py: lo hace él mismo.
    with pytest.MonkeyPatch.context() as cambios:
        cambios.chdir(CARPETA_PRINCIPAL)
        prueba = AppTest.from_file(APP, default_timeout=60)
        prueba.run()
    return prueba


def test_la_app_corre_sin_errores(app):
    assert not app.exception, [error.value for error in app.exception]
    assert not app.error, [error.value for error in app.error]


def test_tiene_las_cuatro_pestanas(app):
    # app.tabs también trae las pestañas internas del visor 3D (Variante / Proteína normal)
    etiquetas = {pestana.label for pestana in app.tabs}
    assert {":material/assignment: Reporte del paciente", ":material/genetics: Variantes conocidas",
            ":material/bar_chart: Regiones", ":material/deployed_code: Estructura 3D",
            ":material/public: Poblaciones"} <= etiquetas


def test_el_reporte_usa_el_paciente_de_prueba(app):
    # Sin subir un archivo, el reporte se hace con el primer paciente simulado
    assert any("paciente_prueba.vcf" in encabezado.value for encabezado in app.subheader)
    assert app.metric[0].value == "9"   # 9 variantes en paciente_prueba.vcf


def test_el_reporte_muestra_la_cobertura_simulada(app):
    assert any(encabezado.value == "Reporte del mapeo" for encabezado in app.subheader)
    # CD3E y CD247 tienen exones con poca cobertura en la simulación
    avisos = " ".join(aviso.value for aviso in app.warning)
    assert "CD3E" in avisos and "CD247" in avisos


@pytest.mark.parametrize("gen", ["CD3D", "CD3E", "CD3G", "CD247"])
def test_cada_proteina_en_cada_seccion(gen):
    prueba = AppTest.from_file(APP, default_timeout=60)
    prueba.run()
    # En Variantes, Regiones y Estructura 3D la proteína se elige con botones (segmented_control)
    for clave in ("variantes_gen", "regiones_gen", "estructura_gen"):
        [botones] = [b for b in prueba.segmented_control if b.key == clave]
        botones.set_value(gen)
    prueba.run()
    assert not prueba.exception, [error.value for error in prueba.exception]
    assert not prueba.error, [error.value for error in prueba.error]


def test_reporte_con_poblacion_de_origen():
    prueba = AppTest.from_file(APP, default_timeout=60)
    prueba.run()
    prueba.selectbox(key="reporte_poblacion").set_value("amr")
    prueba.selectbox(key="poblaciones_gen").set_value("CD247")
    prueba.run()
    assert not prueba.exception, [error.value for error in prueba.exception]
    assert not prueba.error, [error.value for error in prueba.error]


def test_paciente_con_fase():
    prueba = AppTest.from_file(APP, default_timeout=60)
    prueba.run()
    prueba.selectbox(key="reporte_ejemplo").select_index(2)   # con fase de lecturas largas
    prueba.run()
    assert not prueba.exception, [error.value for error in prueba.exception]
    assert any("paciente_fase.vcf" in encabezado.value for encabezado in prueba.subheader)


def test_el_otro_paciente_simulado():
    prueba = AppTest.from_file(APP, default_timeout=60)
    prueba.run()
    prueba.selectbox(key="reporte_ejemplo").select_index(1)   # variantes nuevas (sin VEP)
    prueba.run()
    assert not prueba.exception, [error.value for error in prueba.exception]
    assert any("paciente_variantes_nuevas.vcf" in encabezado.value for encabezado in prueba.subheader)
    # Este ejemplo no tiene cobertura: se avisa que no se sabe qué quedó sin mirar
    assert any("Sin archivo de cobertura" in aviso.value for aviso in prueba.info)
