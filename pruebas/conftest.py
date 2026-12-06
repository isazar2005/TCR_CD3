"""
Configuración común de las pruebas (pytest la lee sola antes de correrlas).

Los scripts de analisis/ usan rutas relativas a la carpeta principal del
proyecto (por ejemplo "datos/ejemplos/variantes_conocidas.csv"), así que:
  1. se agrega analisis/ a la ruta de búsqueda de Python, para poder hacer
     "import reporte" e "import variantes_conocidas";
  2. cada prueba corre parada en la carpeta principal, sin importar desde
     dónde se llame a pytest.

Uso (desde la carpeta principal):
  pytest pruebas/        # todas
  pytest pruebas/ -v     # una línea por prueba
"""

import sys
from pathlib import Path

import pytest

CARPETA_PRINCIPAL = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(CARPETA_PRINCIPAL / "analisis"))


@pytest.fixture(autouse=True)
def correr_desde_la_carpeta_principal(monkeypatch):
    monkeypatch.chdir(CARPETA_PRINCIPAL)
