"""
App principal: todo en una sola página, con una pestaña por sección.

Uso (desde la carpeta principal del proyecto):
  streamlit run interfaz/app.py

Cada sección es un archivo aparte de interfaz/ con una función mostrar().
También se puede abrir sola (por ejemplo, streamlit run interfaz/ver_variantes.py).
"""

from pathlib import Path

import streamlit as st

import ver_estructura
import ver_poblaciones
import ver_proteinas
import ver_reporte
import ver_variantes

# Logo de NaTe (el nombre viene de las mascotas de los dos integrantes).
# nate_logo_final.png: arcos con los colores de las regiones de CD3ε, ">NaTe" en
# JetBrains Mono y fondo transparente (solo la etiqueta tiene fondo); nate_icono.png es
# para tamaños pequeños. Cómo se hicieron: documentos/logo/README.md.
IMAGENES = Path(__file__).parent / "imagenes"
LOGO = IMAGENES / "nate_logo_final.png"
ICONO = IMAGENES / "nate_icono.png"

st.set_page_config(page_title="NaTe · TCR-CD3", page_icon=str(ICONO), layout="wide")
st.logo(str(ICONO), size="large")   # esquina superior izquierda

# ---------------------------------------------------------------
# Encabezado (siempre visible)
# ---------------------------------------------------------------
columna_logo, columna_titulo = st.columns([1, 6], vertical_alignment="center")
with columna_logo:
    # width="stretch": ocupa el ancho de la columna. Con un número (ej. width=140) Streamlit
    # reduce la imagen a 140 píxeles en el servidor y en pantallas Retina se ve borrosa
    st.image(str(LOGO), width="stretch")
with columna_titulo:
    st.title("NaTe")
    st.markdown(
        "Variantes del complejo **TCR-CD3**: identifica y caracteriza variantes en "
        "**CD3D, CD3E, CD3G y CD247** (CD3δ, CD3ε, CD3γ y CD3ζ) y las relaciona con "
        "inmunodeficiencias reportadas en ClinVar."
    )
st.info("Herramienta con fines informativos y de apoyo al análisis bioinformático. "
        "No sustituye una evaluación ni un diagnóstico clínico.", icon=":material/info:")

with st.expander("Acerca del proyecto"):
    st.markdown(
        """
| Pestaña | Qué muestra |
|---|---|
| **Reporte del paciente** | Sube un VCF y obtén sus variantes por prioridad, con calidad, cambio en la proteína, clasificación de ClinVar e interpretación por herencia |
| **Variantes conocidas** | Las 930 variantes de ClinVar sobre cada proteína, con filtros y visor 3D |
| **Regiones** | Regiones funcionales de las 4 proteínas (UniProt) |
| **Estructura 3D** | Modelos de AlphaFold coloreados por confianza o por región |
| **Poblaciones** | Portadores y afectados esperados por gen y población (gnomAD) |

**Flujo**

```
FASTQ (Nanopore) → calidad → mapeo a GRCh38 → llamado de variantes → VCF
VCF → anotación (proteína, región, ITAM, ClinVar) → prioridad → reporte
```

Proyecto de *Fundamentos de Programación para Ciencias Biológicas*.
Santiago Matta Muñoz y María José Oquendo Chavarría.

**Tema claro u oscuro:** menú ⋮ (arriba a la derecha) → *Light*, *Dark* o *System* (el del computador).
"""
    )

# ---------------------------------------------------------------
# Pestañas: cada una llama a la función mostrar() de su archivo
# ---------------------------------------------------------------
pestana_reporte, pestana_variantes, pestana_regiones, pestana_estructura, pestana_poblaciones = st.tabs(
    [":material/assignment: Reporte del paciente", ":material/genetics: Variantes conocidas",
     ":material/bar_chart: Regiones", ":material/deployed_code: Estructura 3D",
     ":material/public: Poblaciones"])

with pestana_reporte:
    ver_reporte.mostrar()
with pestana_variantes:
    ver_variantes.mostrar()
with pestana_regiones:
    ver_proteinas.mostrar()
with pestana_estructura:
    ver_estructura.mostrar()
with pestana_poblaciones:
    ver_poblaciones.mostrar()
