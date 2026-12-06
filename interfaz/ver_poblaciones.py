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


ENFERMEDADES = Path("datos/enfermedades/enfermedades_por_gen.csv")

# Confianza según cuántos alelos patogénicos se vieron en esa población: con muy pocos,
# un solo alelo más o menos cambia mucho el resultado
CONFIANZA = [(10, "Datos suficientes", "#4f9a68"), (3, "Pocos datos", "#d9822b"),
             (1, "Muy pocos datos", "#d64545")]
GRIS = "rgba(128,128,128,0.14)"


def redondear(numero):
    """Dos cifras significativas, con espacio de miles: 4975 → '5 000', 12 812 → '13 000'."""
    if numero <= 0 or not math.isfinite(numero):
        return "—"
    cifras = 10 ** (math.floor(math.log10(numero)) - 1)
    return f"{round(numero / cifras) * cifras:,.0f}".replace(",", " ")


def una_en(probabilidad):
    """'1 en 99 millones' o '1 de 5 000'."""
    n = 1 / probabilidad
    if n >= 1e6:
        return f"1 en {redondear(n / 1e6)} millones"
    return f"1 de {redondear(n)}"


def tarjetas_enfermedades():
    """Una tarjeta por gen con la enfermedad que causa (ClinGen / OMIM)."""
    if not ENFERMEDADES.exists():
        return ""
    tabla = pd.read_csv(ENFERMEDADES, sep=";", encoding="utf-8-sig", dtype=str)
    piezas = []
    for _, fila in tabla.iterrows():
        nombre = fila["Enfermedad_asociada"]
        sigla = nombre.split("(")[-1].rstrip(")") if "(" in nombre else nombre
        piezas.append(
            f"<a href='https://omim.org/entry/{fila['OMIM']}' target='_blank' "
            f"style='text-decoration:none;color:inherit'>"
            f"<div style='background:{GRIS};border-radius:8px;padding:8px 10px'>"
            f"<div style='font-family:monospace;font-size:13px'>{fila['Gen']} · {NOMBRES.get(fila['Gen'], '')}</div>"
            f"<div style='font-size:15px;font-weight:600'>{sigla}</div>"
            f"<div style='font-size:11px;opacity:.65'>{nombre.split(' (')[0]}</div>"
            f"<div style='font-size:11px;opacity:.65'>OMIM {fila['OMIM']} · {fila['Herencia'].lower()}</div>"
            f"</div></a>")
    return f"<div style='display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:8px'>{''.join(piezas)}</div>"


def punnett():
    """Dos padres portadores: 1 sano, 2 portadores, 1 enfermo. Y los 3 pasos del cálculo."""
    def casilla(texto, color):
        return (f"<div style='height:46px;border-radius:6px;background:{color};display:flex;"
                f"align-items:center;justify-content:center;font-size:12px'>{texto}</div>")
    cuadro = (casilla("sano", "rgba(79,154,104,.25)") + casilla("portador", "rgba(217,130,43,.25)")
              + casilla("portador", "rgba(217,130,43,.25)") + casilla("enfermo", "rgba(214,69,69,.3)"))
    pasos = "".join(f"<div style='margin-bottom:6px'><b>{n}</b>&nbsp; {t}</div>" for n, t in [
        (1, "Se toman los alelos dañinos ya conocidos de cada gen (patogénicos en ClinVar)."),
        (2, "Se cuenta cuántas veces aparecen en gnomAD, en personas sanas de cada población."),
        (3, "Con eso se estima cuántas personas son portadoras y cuántas tendrían la enfermedad.")])
    return (f"<div style='display:grid;grid-template-columns:auto minmax(0,1fr);gap:24px;align-items:center'>"
            f"<div><div style='font-size:12px;opacity:.65;margin-bottom:4px'>Hijos de dos padres portadores</div>"
            f"<div style='display:grid;grid-template-columns:repeat(2,80px);gap:4px'>{cuadro}</div>"
            f"<div style='font-size:11px;opacity:.65;margin-top:4px'>25 % sano · 50 % portador · 25 % enfermo</div></div>"
            f"<div style='font-size:14px;line-height:1.5'>"
            f"<div style='font-size:12px;opacity:.65;margin-bottom:6px'>Cómo se calcula</div>{pasos}</div></div>")


def tarjetas_poblacion(riesgo, poblacion):
    """Cuatro tarjetas: 1 de cada N es portador, enfermos esperados y la confianza."""
    piezas = []
    for gen in poblaciones.GENES:
        fila = riesgo[(riesgo["gen"] == gen) & (riesgo["poblacion"] == poblacion)]
        if fila.empty:
            continue
        fila = fila.iloc[0]
        vistos = int(fila["alelos_patogenicos_vistos"])
        if fila["q_es_limite_superior"]:
            principal = f"menos de {una_en(fila['portadores'])}"
            enfermos = f"menos de {una_en(fila['afectados'])}"
            confianza, color = "No se vio ningún alelo dañino", "#8A776D"
        else:
            principal = una_en(fila["portadores"])
            enfermos = una_en(fila["afectados"])
            confianza, color = next((t, c) for minimo, t, c in CONFIANZA if vistos >= minimo)
            confianza += f" ({vistos} {'alelo' if vistos == 1 else 'alelos'})"
        detalle = (f"<div style='font-size:11px;opacity:.6;margin-top:2px'>Alelo más frecuente: "
                   f"{fila['variante_principal'].replace(' de q)', ' del total)')}</div>"
                   if fila["variante_principal"] else "")
        piezas.append(
            f"<div style='border:1px solid rgba(128,128,128,.25);border-radius:8px;padding:10px 12px'>"
            f"<div style='font-size:12px;opacity:.65'>{gen} · {NOMBRES.get(gen, '')}</div>"
            f"<div style='font-size:22px;font-weight:600;line-height:1.3'>{principal}</div>"
            f"<div style='font-size:12px;opacity:.75'>personas es portadora</div>"
            f"<div style='font-size:12px;opacity:.65;margin-top:6px'>Enfermos esperados: {enfermos}</div>"
            f"<div style='font-size:12px;color:{color};margin-top:6px'>{confianza}</div>{detalle}</div>")
    return f"<div style='display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:8px'>{''.join(piezas)}</div>"


def mostrar():
    st.header("¿Qué tan común es ser portador?")
    st.markdown("Cada gen del complejo, si se daña en **sus dos copias**, causa una "
                "inmunodeficiencia distinta. Quien tiene **una sola copia** dañada está sano: es "
                "**portador** y puede pasarla a sus hijos.")

    riesgo = poblaciones.leer_riesgo()
    if riesgo is None:
        st.error("Falta la tabla de riesgo. Corre:\n\n`python analisis/poblaciones.py descargar` y "
                 "`python analisis/poblaciones.py riesgo`")
        return
    riesgo["q_es_limite_superior"] = riesgo["q_es_limite_superior"].astype(str) == "True"
    for columna in ("q", "portadores", "afectados"):
        riesgo[columna] = pd.to_numeric(riesgo[columna], errors="coerce")
    riesgo = riesgo[riesgo["poblacion"].isin(ORDEN) & riesgo["portadores"].notna()]

    # 1. Las 4 enfermedades y cómo se heredan
    st.html(tarjetas_enfermedades())
    st.html(punnett())

    # 2. Una población a la vez
    st.subheader("En una población")
    nombres = dict(zip(riesgo["poblacion"], riesgo["nombre_poblacion"]))
    opciones = [p for p in ORDEN if p in nombres]
    poblacion = st.selectbox("Población (grupos de ancestría de gnomAD)", opciones,
                             index=opciones.index("amr") if "amr" in opciones else 0,
                             format_func=nombres.get, key="poblaciones_poblacion",
                             help="Son grupos de ancestría genética, no nacionalidades. La más "
                                  "cercana a Colombia es Latina / americana mezclada.")
    st.html(tarjetas_poblacion(riesgo, poblacion))
    st.caption("Si el paciente del Reporte es portador, estos números se usan para estimar el "
               "riesgo de sus hijos con una pareja de la misma población.")

    # 3. El detalle, para quien lo quiera
    with st.expander("Comparar todas las poblaciones"):
        dibujar(riesgo)
        st.caption("Punto lleno: frecuencia medida. Punto vacío: no se vio ningún alelo patogénico en "
                   "esa población; el valor es un límite (regla del 3), la frecuencia real es menor "
                   "(más hacia la derecha). Amish no aparece: casi no tiene datos para estos genes.")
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

    with st.expander("Cómo se calcula y qué tener en cuenta"):
        st.markdown(
            "- Si *q* es la frecuencia de los alelos patogénicos de un gen en una población, con "
            "Hardy-Weinberg: **portadores ≈ 2q** y **enfermos ≈ q²**. Datos de gnomAD v4 (exomas y "
            "genomas); alelos patogénicos o probablemente patogénicos de ClinVar.\n"
            "- Si no se vio ningún alelo, se usa la **regla del 3**: con 95 % de confianza, "
            "q < 3 / alelos secuenciados. Por eso esas tarjetas dicen \"menos de\".\n"
            "- La población *Latina / americana mezclada* tiene unos 44 000 alelos secuenciados: "
            "con tan pocos datos, un solo alelo cambia mucho el resultado.\n"
            "- **CD247**: casi todo *q* es **p.Gln101Ter**; en población finlandesa sale 1 de cada 562.\n"
            "- **CD3G**: buena parte de *q* son **p.Lys71fs** y **p.Trp72fs**, dos cambios de una base "
            "en una zona repetitiva: pueden ser errores de secuenciación (el mismo error típico de "
            "Nanopore) y estar inflando *q*.\n"
            "- Solo cuentan los alelos ya clasificados en ClinVar: el número real de portadores "
            "probablemente es algo mayor.\n"
            "- gnomAD excluye a personas con enfermedades pediátricas graves, pero no a portadores sanos: "
            "es justo la población que se necesita para estimar portadores.")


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
    # Sin la barra de herramientas de Plotly: tapaba el título del último panel
    st.plotly_chart(fig, key="poblaciones_grafico", config={"displayModeBar": False})


if __name__ == "__main__":   # streamlit run interfaz/ver_poblaciones.py
    mostrar()
