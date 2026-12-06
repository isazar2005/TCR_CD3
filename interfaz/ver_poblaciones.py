"""
Riesgo por población: cuántas personas son portadoras de un alelo patogénico de
cada gen, según gnomAD (la tabla la calcula analisis/poblaciones.py).
Es una sección de la app principal (interfaz/app.py); también se puede abrir sola:
  streamlit run interfaz/ver_poblaciones.py
"""

import math
import sys
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from comun import NOMBRES

# Para poder hacer "import poblaciones" (el script está en analisis/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "analisis"))
import poblaciones  # noqa: E402

COLOR = "#257de0"   # un solo color: cada panel es un gen, no hace falta distinguir por color
# Orden de las filas: primero el total y la población más cercana a Colombia
ORDEN = ["total", "amr", "afr", "nfe", "fin", "asj", "eas", "sas", "mid", "remaining"]


def mostrar():
    st.header("Riesgo por población (gnomAD)")
    st.markdown(
        "Las 4 enfermedades son **autosómicas recesivas**. Si *q* es la frecuencia de los alelos "
        "patogénicos de un gen (los de ClinVar) en una población, con Hardy-Weinberg: "
        "**portadores ≈ 2q** y **afectados ≈ q²**. Datos de gnomAD v4 (exomas y genomas).")

    riesgo = poblaciones.leer_riesgo()
    if riesgo is None:
        st.error("Falta la tabla de riesgo. Corre:\n\n`python analisis/poblaciones.py descargar` y "
                 "`python analisis/poblaciones.py riesgo`")
        return
    riesgo["q_es_limite_superior"] = riesgo["q_es_limite_superior"].astype(str) == "True"
    for columna in ("q", "portadores", "afectados"):
        riesgo[columna] = pd.to_numeric(riesgo[columna], errors="coerce")
    riesgo = riesgo[riesgo["poblacion"].isin(ORDEN) & riesgo["portadores"].notna()]

    dibujar(riesgo)

    st.caption("Punto lleno: frecuencia medida. Punto vacío: no se vio ningún alelo patogénico en "
               "esa población; el valor es un límite (regla del 3), la frecuencia real es menor "
               "(más hacia la derecha). Amish no aparece: casi no tiene datos para estos genes.")

    with st.expander("Para leerlo bien"):
        st.markdown(
            "- Las poblaciones de gnomAD son **grupos de ancestría genética**, no nacionalidades. "
            "La más cercana a Colombia es *Latina / americana mezclada*, con unos 44 000 alelos "
            "secuenciados: con tan pocos datos, un solo alelo cambia mucho el resultado.\n"
            "- **CD247**: casi todo *q* es **p.Gln101Ter**; en población finlandesa sale 1 de cada 562.\n"
            "- **CD3G**: buena parte de *q* son **p.Lys71fs** y **p.Trp72fs**, dos cambios de una base "
            "en una zona repetitiva: pueden ser errores de secuenciación (el mismo error típico de "
            "Nanopore) y estar inflando *q*.\n"
            "- gnomAD excluye a personas con enfermedades pediátricas graves, pero no a portadores sanos: "
            "es justo la población que se necesita para estimar portadores.")

    st.subheader("Tabla por gen")
    gen = st.selectbox("Gen", poblaciones.GENES, format_func=lambda g: f"{g} ({NOMBRES.get(g, g)})",
                       key="poblaciones_gen")
    del_gen = riesgo[riesgo["gen"] == gen].copy()
    del_gen["orden"] = del_gen["poblacion"].map({p: i for i, p in enumerate(ORDEN)})
    del_gen = del_gen.sort_values("orden")
    st.dataframe(pd.DataFrame({
        "población": del_gen["nombre_poblacion"],
        "alelos patogénicos vistos": del_gen["alelos_patogenicos_vistos"],
        "alelos secuenciados": del_gen["alelos_secuenciados"],
        "portadores": [poblaciones.texto_frecuencia(p, l) for p, l
                       in zip(del_gen["portadores"], del_gen["q_es_limite_superior"])],
        "afectados esperados": [poblaciones.texto_frecuencia(a, l) for a, l
                                in zip(del_gen["afectados"], del_gen["q_es_limite_superior"])],
        "alelo que más aporta": del_gen["variante_principal"],
    }), hide_index=True)


def dibujar(riesgo):
    """Un panel por gen; cada fila una población; x = '1 de cada N personas es portadora' (log)."""
    fig = make_subplots(rows=1, cols=4, shared_yaxes=True, horizontal_spacing=0.03,
                        subplot_titles=[f"{gen} ({NOMBRES.get(gen, gen)})" for gen in poblaciones.GENES])
    nombres = {fila["poblacion"]: fila["nombre_poblacion"] for _, fila in riesgo.iterrows()}
    filas_y = [nombres[p] for p in ORDEN if p in nombres]
    for columna, gen in enumerate(poblaciones.GENES, start=1):
        del_gen = riesgo[riesgo["gen"] == gen]
        for es_limite in (False, True):
            parte = del_gen[del_gen["q_es_limite_superior"] == es_limite]
            fig.add_trace(go.Scatter(
                x=1 / parte["portadores"], y=parte["nombre_poblacion"], mode="markers",
                marker=dict(size=10, color="white" if es_limite else COLOR,
                            line=dict(color=COLOR, width=2)),
                customdata=parte[["alelos_patogenicos_vistos", "alelos_secuenciados", "variante_principal"]],
                hovertemplate=(("Menos de " if es_limite else "") + "1 de cada %{x:,.0f} es portadora"
                               "<br>%{y}<br>Alelos patogénicos vistos: %{customdata[0]} de %{customdata[1]:,}"
                               "<br>%{customdata[2]}<extra>" + gen + "</extra>"),
                showlegend=False,
            ), row=1, col=columna)
    # La misma escala en los 4 paneles, para poder comparar los genes
    valores = 1 / riesgo["portadores"]
    rango = [math.log10(valores.min() / 1.5), math.log10(valores.max() * 1.5)]
    fig.update_xaxes(type="log", range=rango, showgrid=True, gridcolor="rgba(128,128,128,0.15)",
                     tickvals=[300, 1000, 3000, 10000, 30000],
                     ticktext=["300", "1 000", "3 000", "10 000", "30 000"])
    fig.update_yaxes(categoryorder="array", categoryarray=filas_y, autorange="reversed",
                     automargin=True)
    fig.update_layout(height=450, margin=dict(t=40, r=10, b=60))
    fig.add_annotation(text="1 de cada N personas es portadora (más a la derecha = más raro)",
                       xref="paper", yref="paper", x=0.5, y=-0.14, showarrow=False)
    st.plotly_chart(fig, key="poblaciones_grafico")


if __name__ == "__main__":   # streamlit run interfaz/ver_poblaciones.py
    mostrar()
