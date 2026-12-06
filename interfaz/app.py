"""
App principal: junta todas las páginas en un menú.

Uso (desde la carpeta principal del proyecto):
  streamlit run interfaz/app.py

Cada página es un archivo aparte de interfaz/ y también se puede abrir sola
(por ejemplo, streamlit run interfaz/ver_variantes.py).
"""

import streamlit as st

st.set_page_config(page_title="TCR-CD3", page_icon="🧬", layout="wide")


def inicio():
    st.title("Variantes del complejo TCR-CD3")
    st.markdown(
        "Herramienta para identificar y caracterizar variantes en **CD3D, CD3E, CD3G y "
        "CD247** (CD3δ, CD3ε, CD3γ y CD3ζ) y relacionarlas con patologías inmunológicas "
        "reportadas en ClinVar."
    )
    st.info("Herramienta con fines informativos y de apoyo al análisis bioinformático. "
            "No sustituye una evaluación ni un diagnóstico clínico.", icon="ℹ️")
    st.markdown(
        """
#### Páginas

| Página | Qué muestra |
|---|---|
| **Reporte de un paciente** | Sube un VCF y obtén sus variantes por prioridad, con calidad, cambio en la proteína y clasificación de ClinVar |
| **Variantes conocidas** | Las 930 variantes de ClinVar sobre cada proteína, con filtros y visor 3D |
| **Regiones** | Regiones funcionales de las 4 proteínas (UniProt) |
| **Estructura 3D** | Modelos de AlphaFold coloreados por confianza o por región |

#### Flujo

```
FASTQ (Nanopore) → calidad → mapeo a GRCh38 → llamado de variantes → VCF
VCF → anotación (proteína, región, ITAM, ClinVar) → prioridad → reporte
```

Proyecto de *Fundamentos de Programación para Ciencias Biológicas*.
Santiago Matta Muñoz y María José Oquendo Chavarría.
"""
    )


menu = st.navigation({
    "": [st.Page(inicio, title="Inicio", icon="🏠", default=True)],
    "Paciente": [st.Page("ver_reporte.py", title="Reporte de un paciente", icon="📋")],
    "Referencia": [
        st.Page("ver_variantes.py", title="Variantes conocidas", icon="🧬"),
        st.Page("ver_proteinas.py", title="Regiones", icon="📊"),
        st.Page("ver_estructura.py", title="Estructura 3D", icon="🧊"),
    ],
})
menu.run()
