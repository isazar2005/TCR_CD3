"""
Lo que comparten las secciones de la interfaz: colores, carriles del dibujo y
nombres de las regiones de datos/regiones_funcionales/regiones.csv.
"""

import pandas as pd
import streamlit as st

ARCHIVO_REGIONES = "datos/regiones_funcionales/regiones.csv"

# Color de cada región (las mismas en el dibujo de barras y en el visor 3D);
# las que no estén aquí salen en gris
COLORES = {
    "peptido_senal": "#9e9e9e",
    "extracelular": "#4c9be8",
    "transmembrana": "#f2b134",
    "citoplasmatico": "#7cc47f",
    "Ig-like": "#1f5fa8",
    "ITAM": "#d64545",
}

# En qué fila ("carril") del dibujo de barras va cada tipo de región
CARRILES = {
    "peptido_senal": "Topología",
    "dominio_topologico": "Topología",
    "transmembrana": "Topología",
    "dominio": "Dominios",
    "motif": "Motivos",
}

# Nombre de cada proteína
NOMBRES = {"CD3E": "CD3ε", "CD3D": "CD3δ", "CD3G": "CD3γ", "CD247": "CD3ζ"}


def leer_regiones():
    return pd.read_csv(ARCHIVO_REGIONES)


def nombre_region(fila):
    """El nombre que se muestra para cada fila de regiones.csv."""
    if fila["tipo"] in ("peptido_senal", "transmembrana"):
        return fila["tipo"]
    return fila["descripcion"]


def carril(fila):
    """En qué fila del dibujo de barras va cada región."""
    if fila["tipo"] == "region":
        return fila["descripcion"]
    return CARRILES.get(fila["tipo"], "Otros")


def tema_oscuro():
    """True si la persona está viendo la app con el tema oscuro (Streamlit 1.46+)."""
    tema = getattr(getattr(st, "context", None), "theme", None)
    return getattr(tema, "type", None) == "dark"


def fondo_3d():
    """Fondo del visor 3D: igual al de la página, para que no quede un cuadro blanco."""
    return "#17130F" if tema_oscuro() else "#FBF7F0"
