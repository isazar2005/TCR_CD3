"""
Regiones funcionales de las 4 proteínas, en barras (datos de regiones.csv).
Es una sección de la app principal (interfaz/app.py); también se puede abrir sola:
  streamlit run interfaz/ver_proteinas.py
"""

import plotly.graph_objects as go
import streamlit as st

from comun import COLORES, carril, leer_regiones, nombre_region


def mostrar():
    st.header("Regiones funcionales del complejo CD3")

    # Leer el CSV y elegir la proteína que queremos ver
    regiones = leer_regiones()
    gen = st.selectbox("Proteína", regiones["gen"].unique(), key="regiones_gen")
    datos_gen = regiones[regiones["gen"] == gen]

    # Dibujar una barra horizontal por cada fila del CSV
    fig = go.Figure()
    for _, fila in datos_gen.iterrows():
        nombre = nombre_region(fila)
        fig.add_trace(go.Bar(
            y=[carril(fila)],                          # en qué carril va
            base=[fila["inicio"]],                     # dónde empieza
            x=[fila["fin"] - fila["inicio"]],          # cuánto mide
            orientation="h",
            name=nombre,
            text=nombre,
            textposition="inside",
            insidetextanchor="middle",
            marker_color=COLORES.get(nombre, "#bdbdbd"),
            hovertemplate=f"<b>{nombre}</b><br>Posición {fila['inicio']}–{fila['fin']}<extra></extra>",
        ))

    # Orden de los carriles, de arriba hacia abajo
    otras_regiones = list(datos_gen.loc[datos_gen["tipo"] == "region", "descripcion"])
    orden_carriles = ["Topología", "Dominios"] + otras_regiones

    fig.update_layout(
        barmode="overlay",
        showlegend=False,
        height=120 + 45 * len(orden_carriles),
        margin=dict(t=20),
        xaxis_title="Posición (aminoácido)",
        xaxis_range=[0, datos_gen["fin"].max() + 5],
        yaxis=dict(categoryorder="array", categoryarray=orden_carriles, autorange="reversed"),
    )
    st.plotly_chart(fig, key="regiones_barras")

    # La tabla debajo, para comparar con el dibujo
    st.subheader("Datos del CSV")
    st.dataframe(datos_gen)


if __name__ == "__main__":   # streamlit run interfaz/ver_proteinas.py
    mostrar()
