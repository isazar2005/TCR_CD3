"""
Regiones: cómo está hecha cada proteína del complejo y para qué sirve cada parte.

Es la parte informativa de la herramienta y también su base: cuando el Reporte dice
que una variante "cae en el ITAM" o "en la transmembrana", lo sabe por estas regiones
(datos/regiones_funcionales/regiones.csv, tomadas a mano de UniProt).

Es una sección de la app principal (interfaz/app.py); también se puede abrir sola:
  streamlit run interfaz/ver_proteinas.py
"""

from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from comun import COLORES, NOMBRES, carril, leer_regiones, nombre_region
from ficha_visual import LINEA_DIBUJO, como_imagen

ENFERMEDADES = Path("datos/enfermedades/enfermedades_por_gen.csv")
ACENTO = "#C06A52"     # terracota del logo: la proteína elegida en el esquema
GRIS_CADENA = "#BDB2AB"
TCR = "#7F978A"        # salvia: el TCR αβ (no es parte de este análisis)

# Nombre para mostrar de cada región o carril del CSV
BONITOS = {"peptido_senal": "Péptido señal", "extracelular": "Extracelular", "Ig-like": "Ig-like",
           "transmembrana": "Transmembrana", "citoplasmatico": "Citoplasmático", "ITAM": "ITAM",
           "di_leucina": "Di-leucina", "union_NUMB": "Unión a NUMB",
           "rica_en_prolinas": "Rica en prolinas", "Motivos": "Motivos"}

# Qué hace cada región y qué puede pasar si hay una variante ahí (resumen de la bitácora)
QUE_HACE = {
    "peptido_senal": ("Una etiqueta que lleva la proteína a la membrana; después se corta.",
                      "La proteína puede no llegar a la superficie, aunque esta parte no quede en "
                      "la proteína final."),
    "extracelular": ("La parte que queda fuera de la célula, donde las cadenas se tocan entre sí.",
                     "Puede cambiar cómo se une esta cadena con las demás."),
    "Ig-like": ("Un dominio plegado como los de los anticuerpos, sujeto por un puente disulfuro. "
                "Une las parejas CD3εγ y CD3εδ.",
                "Puede desarmar el plegamiento y separar la pareja."),
    "transmembrana": ("Una hélice que atraviesa la membrana. Sus aminoácidos con carga encajan con "
                      "los del TCR.",
                      "Puede impedir que el complejo se arme y llegue a la superficie."),
    "citoplasmatico": ("La cola dentro de la célula, flexible y sin forma fija. Por aquí sale la señal.",
                       "Puede afectar la señal. Como no tiene forma fija, el visor 3D no ayuda a "
                       "interpretarla."),
    "ITAM": ("El interruptor de la señal: dos tirosinas en el patrón YxxL/I. Lck las fosforila y "
             "ZAP-70 se une a ellas.",
             "Si cambia una tirosina o la L/I, la señal se puede apagar: el reporte la marca con ★."),
    "di_leucina": ("Una señal de internalización (L153–L154). Cuando PKC fosforila la serina 148, "
                   "la célula retira el TCR de su superficie.",
                   "Puede alterar cuánto receptor queda en la superficie."),
    "union_NUMB": ("La zona donde se une NUMB, una proteína que ayuda a internalizar el receptor.",
                   "Podría alterar cuándo la célula retira el receptor."),
    "rica_en_prolinas": ("Un tramo con muchas prolinas que se une a la proteína Nck cuando el TCR "
                         "se activa.",
                         "Podría debilitar la señal."),
}

# Lo particular de cada proteína (resumen de la bitácora, 23 de octubre)
PROTEINAS = {
    "CD3E": ("11q23.3", "Está dos veces en el complejo: en pareja con CD3γ y con CD3δ. Además del "
             "ITAM tiene una región rica en prolinas y una de unión a NUMB."),
    "CD3D": ("11q23.3", "Hace pareja con CD3ε. Está glicosilada (N38 y N74). UniProt no anota su "
             "dominio Ig-like, por eso no aparece en las barras."),
    "CD3G": ("11q23.3", "Hace pareja con CD3ε. Tiene un motivo de di-leucina que controla cuándo la "
             "célula retira el receptor de su superficie."),
    "CD247": ("1q24.2", "Va en pareja con otra CD3ζ. Casi no tiene parte extracelular (9 "
              "aminoácidos): está hecha para señalizar y aporta 6 de los 10 ITAM del complejo."),
}


def bonito(nombre):
    return BONITOS.get(nombre, nombre)


# ---------------------------------------------------------------
# 1. Esquema del complejo en la membrana
# ---------------------------------------------------------------
def esquema_complejo(gen_elegido):
    """SVG: las 8 cadenas del complejo cruzando la membrana. Las de la proteína elegida
    van en terracota; cada rayita roja de la cola es un ITAM."""
    # (gen, etiqueta, x, ¿tiene dominio extracelular?, número de ITAM)
    cadenas = [("CD3E", "ε", 40, True, 1), ("CD3G", "γ", 82, True, 1),
               ("TCR", "α", 160, True, 0), ("TCR", "β", 202, True, 0),
               ("CD3E", "ε", 280, True, 1), ("CD3D", "δ", 322, True, 1),
               ("CD247", "ζ", 392, False, 3), ("CD247", "ζ", 424, False, 3)]
    membrana = 120
    partes = [f"<rect x='0' y='{membrana}' width='560' height='34' fill='{LINEA_DIBUJO}' opacity='0.25'/>",
              f"<text x='556' y='{membrana - 6}' font-size='10' fill='currentColor' text-anchor='end'>"
              f"fuera de la célula</text>",
              f"<text x='556' y='{membrana + 48}' font-size='10' fill='currentColor' text-anchor='end'>"
              f"dentro de la célula</text>"]
    for gen, letra, x, extracelular, itams in cadenas:
        if gen == "TCR":
            color = TCR
        else:
            color = ACENTO if gen == gen_elegido else GRIS_CADENA
        if extracelular:   # dominio (óvalo) + tallo
            partes.append(f"<line x1='{x}' y1='60' x2='{x}' y2='{membrana}' stroke='{color}' stroke-width='4'/>"
                          f"<ellipse cx='{x}' cy='{48 if gen == 'TCR' else 62}' rx='15' ry='{26 if gen == 'TCR' else 18}' "
                          f"fill='{color}'/>")
            if gen == "TCR":
                partes.append(f"<ellipse cx='{x}' cy='92' rx='13' ry='14' fill='{color}'/>")
        else:
            partes.append(f"<line x1='{x}' y1='108' x2='{x}' y2='{membrana}' stroke='{color}' stroke-width='4'/>")
        partes.append(f"<rect x='{x - 4}' y='{membrana}' width='8' height='34' rx='2' fill='{color}'/>")
        if itams:
            largo = 26 + 22 * itams
            partes.append(f"<line x1='{x}' y1='{membrana + 34}' x2='{x}' y2='{membrana + 34 + largo}' "
                          f"stroke='{color}' stroke-width='3'/>")
            for i in range(itams):
                y = membrana + 52 + 22 * i
                partes.append(f"<rect x='{x - 7}' y='{y}' width='14' height='8' rx='2' fill='#d64545'/>")
        etiqueta_y = 14 if gen == "TCR" else 32
        partes.append(f"<text x='{x}' y='{etiqueta_y if extracelular else 100}' font-size='13' "
                      f"font-weight='bold' fill='currentColor' text-anchor='middle'>{letra}</text>")
    # Nombres de las parejas, abajo
    for x, texto in [(61, "CD3εγ"), (181, "TCR αβ"), (301, "CD3εδ"), (408, "CD3ζζ")]:
        partes.append(f"<text x='{x}' y='274' font-size='11' fill='currentColor' text-anchor='middle'>{texto}</text>")
    return como_imagen(f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 560 282' "
                       f"font-family='sans-serif'>{''.join(partes)}</svg>")


# ---------------------------------------------------------------
# 2. Ficha de la proteína
# ---------------------------------------------------------------
def ficha_proteina(gen, datos_gen):
    lugar, texto = PROTEINAS.get(gen, ("", ""))
    uniprot = datos_gen["uniprot"].iloc[0]
    largo = int(datos_gen["fin"].max())
    itams = int((datos_gen["descripcion"] == "ITAM").sum())
    enfermedad = ""
    if ENFERMEDADES.exists():
        tabla = pd.read_csv(ENFERMEDADES, sep=";", encoding="utf-8-sig", dtype=str)
        fila = tabla[tabla["Gen"] == gen]
        if not fila.empty:
            enfermedad = (f"<a href='https://omim.org/entry/{fila['OMIM'].iloc[0]}' target='_blank' "
                          f"style='color:inherit'>{fila['Enfermedad_asociada'].iloc[0]}</a>")

    def dato(titulo, valor):
        return (f"<div style='background:rgba(128,128,128,.14);border-radius:8px;padding:6px 10px'>"
                f"<div style='font-size:11px;opacity:.65'>{titulo}</div>"
                f"<div style='font-size:15px;font-weight:600'>{valor}</div></div>")
    datos = "".join([
        dato("Gen", gen), dato("Cromosoma", lugar), dato("Largo", f"{largo} aa"), dato("ITAM", itams),
        dato("UniProt", f"<a href='https://www.uniprot.org/uniprotkb/{uniprot}' target='_blank' "
                        f"style='color:inherit'>{uniprot}</a>")])
    return (f"<div style='font-size:24px;font-weight:600'>{NOMBRES.get(gen, gen)}</div>"
            f"<div style='display:grid;grid-template-columns:repeat(5,minmax(0,1fr));gap:6px;margin:8px 0'>"
            f"{datos}</div>"
            f"<div style='font-size:14px;line-height:1.5'>{texto}</div>"
            + (f"<div style='font-size:13px;opacity:.8;margin-top:8px'>Si se dañan las dos copias: "
               f"{enfermedad} (herencia autosómica recesiva)</div>" if enfermedad else ""))


# ---------------------------------------------------------------
# 3. Barras de regiones (UniProt)
# ---------------------------------------------------------------
def barras(datos_gen):
    fig = go.Figure()
    for _, fila in datos_gen.iterrows():
        nombre = nombre_region(fila)
        fig.add_trace(go.Bar(
            y=[bonito(carril(fila))],                  # en qué carril va
            base=[fila["inicio"]],                     # dónde empieza
            x=[fila["fin"] - fila["inicio"] + 1],      # cuánto mide
            orientation="h",
            name=bonito(nombre),
            text=bonito(nombre) if fila["fin"] - fila["inicio"] >= 12 else "",   # el carril ya lo nombra
            textposition="inside",
            textangle=0,
            insidetextanchor="middle",
            marker_color=COLORES.get(nombre, "#bdbdbd"),
            hovertemplate=f"<b>{bonito(nombre)}</b><br>Posición {fila['inicio']}–{fila['fin']}<extra></extra>",
        ))
    otras_regiones = [bonito(d) for d in datos_gen.loc[datos_gen["tipo"] == "region", "descripcion"]]
    orden_carriles = ["Topología", "Dominios", "Motivos"] + otras_regiones
    orden_carriles = [c for c in orden_carriles if c in {bonito(carril(f)) for _, f in datos_gen.iterrows()}]
    fig.update_layout(
        barmode="overlay", showlegend=False,
        height=110 + 42 * len(orden_carriles), margin=dict(t=10, b=40),
        xaxis_title="Posición (aminoácido)", xaxis_range=[0, datos_gen["fin"].max() + 5],
        yaxis=dict(categoryorder="array", categoryarray=orden_carriles, autorange="reversed"),
    )
    st.plotly_chart(fig, key="regiones_barras", config={"displayModeBar": False})


# ---------------------------------------------------------------
# 4. Qué hace cada región
# ---------------------------------------------------------------
def tarjetas_regiones(datos_gen):
    vistas, piezas = set(), []
    for _, fila in datos_gen.iterrows():
        nombre = nombre_region(fila)
        if nombre in vistas or nombre not in QUE_HACE:
            continue
        vistas.add(nombre)
        que, importa = QUE_HACE[nombre]
        color = COLORES.get(nombre, "#bdbdbd")
        piezas.append(
            f"<div style='border:1px solid rgba(128,128,128,.25);border-left:5px solid {color};"
            f"border-radius:0;padding:8px 12px'>"
            f"<div style='font-size:14px;font-weight:600'>{bonito(nombre)} "
            f"<span style='font-weight:400;opacity:.6;font-size:12px'>{fila['inicio']}–{fila['fin']}</span></div>"
            f"<div style='font-size:13px;margin-top:2px'>{que}</div>"
            f"<div style='font-size:12px;opacity:.7;margin-top:4px'><b>Si hay una variante aquí:</b> {importa}</div></div>")
    return f"<div style='display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:8px'>{''.join(piezas)}</div>"


def mostrar():
    st.header("Cómo está hecha cada proteína")
    st.markdown("El receptor de los linfocitos T es un **complejo de 8 cadenas**: el TCR αβ reconoce "
                "el antígeno y las cadenas **CD3** (ε, δ, γ y ζ) llevan la señal al interior de la "
                "célula. Cada cadena tiene partes con funciones distintas; saber en cuál cae una "
                "variante es la base del reporte.")

    regiones = leer_regiones()
    genes = list(regiones["gen"].unique())
    gen = st.segmented_control("Proteína", genes, default="CD3E" if "CD3E" in genes else genes[0],
                               format_func=lambda g: f"{NOMBRES.get(g, g)} · {g}", key="regiones_gen")
    gen = gen or genes[0]
    datos_gen = regiones[regiones["gen"] == gen]

    esquema, ficha = st.columns([1, 1.25], gap="large", vertical_alignment="center")
    with esquema:
        st.html(esquema_complejo(gen))
        st.caption("Esquema (no a escala). En color, la proteína elegida; cada rectángulo rojo "
                   "de la cola es un ITAM. En total el complejo tiene 10.")
    with ficha:
        st.html(ficha_proteina(gen, datos_gen))

    st.subheader("Sus regiones, de un extremo al otro")
    st.caption("Del extremo N (posición 1, fuera de la célula) al extremo C (dentro). "
               "Las regiones pueden superponerse: el ITAM está dentro de la cola citoplasmática.")
    barras(datos_gen)

    st.subheader("Qué hace cada región")
    st.html(tarjetas_regiones(datos_gen))

    with st.expander("Datos de origen (regiones.csv, tomado de UniProt)"):
        st.dataframe(datos_gen, hide_index=True)
        st.caption("Se usó siempre la isoforma canónica de UniProt y la numeración desde la "
                   "metionina 1 (la misma de ClinVar y de AlphaFold).")


if __name__ == "__main__":   # streamlit run interfaz/ver_proteinas.py
    mostrar()
