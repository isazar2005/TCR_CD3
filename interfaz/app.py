"""
App principal: todo en una sola página, con una pestaña por sección.

Uso (desde la carpeta principal del proyecto):
  streamlit run interfaz/app.py

Cada sección es un archivo aparte de interfaz/ con una función mostrar().
También se puede abrir sola (por ejemplo, streamlit run interfaz/ver_variantes.py).
"""

import streamlit as st

import ver_estructura
import ver_poblaciones
import ver_proteinas
import ver_reporte
import ver_variantes

st.set_page_config(page_title="TCR-CD3", page_icon="🧬", layout="wide")

# ---------------------------------------------------------------
# Encabezado (siempre visible)
# ---------------------------------------------------------------
st.title("Variantes del complejo TCR-CD3")
st.markdown(
    "Herramienta para identificar y caracterizar variantes en **CD3D, CD3E, CD3G y "
    "CD247** (CD3δ, CD3ε, CD3γ y CD3ζ) y relacionarlas con patologías inmunológicas "
    "reportadas en ClinVar."
)
st.info("Herramienta con fines informativos y de apoyo al análisis bioinformático. "
        "No sustituye una evaluación ni un diagnóstico clínico.", icon="ℹ️")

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
"""
    )

# ---------------------------------------------------------------
# Pestañas: cada una llama a la función mostrar() de su archivo
# ---------------------------------------------------------------
pestana_reporte, pestana_variantes, pestana_regiones, pestana_estructura, pestana_poblaciones = st.tabs(
    ["📋 Reporte del paciente", "🧬 Variantes conocidas", "📊 Regiones", "🧊 Estructura 3D",
     "🌍 Poblaciones"])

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
