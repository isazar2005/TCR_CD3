"""
La forma 3D de cada proteína: modelo de AlphaFold coloreado por confianza (pLDDT) o
por regiones, con una explicación de qué se ve y qué tan confiable es cada parte.
Es una sección de la app principal (interfaz/app.py); también se puede abrir sola:
  streamlit run interfaz/ver_estructura.py
"""

from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import py3Dmol
import streamlit as st

from comun import COLORES, NOMBRES, fondo_3d, leer_regiones, nombre_region
from ver_proteinas import bonito

CARPETA_ESTRUCTURAS = Path("datos/estructuras")

# Orden en que se pintan las regiones. Como se superponen, las que se
# pintan después quedan "encima": primero la topología y luego los
# dominios (así el ITAM se ve sobre la zona citoplasmática).
ORDEN_DE_PINTADO = ["peptido_senal", "dominio_topologico", "transmembrana", "dominio"]


def color_confianza(valor):
    """Los mismos 4 colores que usa la página de AlphaFold."""
    if valor > 90:
        return "#0053D6"   # muy alta
    elif valor > 70:
        return "#65CBF3"   # alta
    elif valor > 50:
        return "#FFDB13"   # baja
    else:
        return "#FF7D45"   # muy baja


NIVELES = [("Muy alta", "> 90", "#0053D6"), ("Alta", "70–90", "#65CBF3"),
           ("Baja", "50–70", "#FFDB13"), ("Muy baja", "< 50", "#FF7D45")]


def nivel(valor):
    return 0 if valor > 90 else 1 if valor > 70 else 2 if valor > 50 else 3


def leer_modelo(archivo_pdb):
    """
    Del PDB saca, por cada aminoácido, su pLDDT y su nombre (solo los carbonos alfa, CA).
    En el formato PDB cada dato ocupa columnas fijas:
      columnas 13-16 -> nombre del átomo     -> linea[12:16]
      columnas 18-20 -> nombre del residuo   -> linea[17:20]
      columnas 23-26 -> número del residuo   -> linea[22:26]
      columnas 61-66 -> B-factor (= pLDDT)   -> linea[60:66]
    """
    pdb = archivo_pdb.read_text()
    plddt, aminoacidos = {}, {}
    for linea in pdb.splitlines():
        if linea.startswith("ATOM") and linea[12:16].strip() == "CA":
            residuo = int(linea[22:26])
            plddt[residuo] = float(linea[60:66])
            aminoacidos[residuo] = linea[17:20]
    return pdb, plddt, aminoacidos


def leyenda_confianza(plddt):
    """Los 4 niveles de AlphaFold con el % de aminoácidos de esta proteína en cada uno."""
    cuenta = [0, 0, 0, 0]
    for valor in plddt.values():
        cuenta[nivel(valor)] += 1
    filas = "".join(
        f"<div style='display:flex;align-items:center;gap:8px;margin:3px 0'>"
        f"<span style='width:14px;height:14px;border-radius:3px;background:{color}'></span>"
        f"<span style='width:72px'>{nombre}</span><span style='width:52px;opacity:.6'>{rango}</span>"
        f"<span style='flex:1;height:8px;border-radius:4px;background:rgba(128,128,128,.18)'>"
        f"<span style='display:block;height:8px;border-radius:4px;width:{100 * n / len(plddt):.0f}%;"
        f"background:{color}'></span></span>"
        f"<span style='width:38px;text-align:right'>{100 * n / len(plddt):.0f}%</span></div>"
        for (nombre, rango, color), n in zip(NIVELES, cuenta))
    return (f"<div style='font-size:12px;opacity:.65;margin-bottom:4px'>Confianza (pLDDT) · % de "
            f"los aminoácidos</div><div style='font-size:13px'>{filas}</div>")


def leyenda_regiones(regiones_gen):
    vistas = dict.fromkeys(nombre_region(f) for _, f in regiones_gen.iterrows()
                           if nombre_region(f) in COLORES)
    return ("<div style='font-size:12px;opacity:.65;margin-bottom:4px'>Regiones (UniProt)</div>"
            + "".join(f"<div style='font-size:13px;margin:3px 0'><span style='color:{COLORES[n]}'>■</span> "
                      f"{bonito(n)}</div>" for n in vistas))


def confianza_por_region(regiones_gen, plddt):
    """Una línea por región: su pLDDT promedio y si la forma 3D es confiable ahí."""
    filas = []
    for _, fila in regiones_gen.iterrows():
        nombre = nombre_region(fila)
        if fila["tipo"] == "region":
            continue
        valores = [plddt[r] for r in range(fila["inicio"], fila["fin"] + 1) if r in plddt]
        if not valores:
            continue
        promedio = sum(valores) / len(valores)
        confiable = promedio >= 70
        filas.append(
            f"<div style='display:flex;align-items:center;gap:8px;margin:4px 0;font-size:13px'>"
            f"<span style='color:{COLORES.get(nombre, '#bdbdbd')}'>■</span>"
            f"<span style='flex:1'>{bonito(nombre)} <span style='opacity:.55'>{fila['inicio']}–{fila['fin']}</span></span>"
            f"<span style='width:34px;text-align:right'>{promedio:.0f}</span>"
            f"<span style='width:92px;font-size:12px;color:{'#4f9a68' if confiable else '#d9822b'}'>"
            f"{'forma confiable' if confiable else 'solo orientativa'}</span></div>")
    return ("<div style='font-size:12px;opacity:.65;margin:14px 0 4px'>Qué tan confiable es cada "
            "región (pLDDT promedio)</div>" + "".join(filas))


def grafico_plddt(plddt, regiones_gen):
    """pLDDT a lo largo de la proteína, con la línea de 70 y las regiones de fondo."""
    fig = go.Figure()
    for _, fila in regiones_gen.iterrows():
        nombre = nombre_region(fila)
        if fila["tipo"] in ("peptido_senal", "dominio_topologico", "transmembrana") and nombre in COLORES:
            fig.add_vrect(x0=fila["inicio"] - 0.5, x1=fila["fin"] + 0.5, fillcolor=COLORES[nombre],
                          opacity=0.15, line_width=0, annotation_text=bonito(nombre),
                          annotation_position="top left", annotation_font_size=10)
    posiciones = list(plddt)
    fig.add_trace(go.Scatter(x=posiciones, y=list(plddt.values()), mode="lines+markers",
                             line=dict(color="#8A776D", width=1.5),
                             marker=dict(size=5, color=[NIVELES[nivel(v)][2] for v in plddt.values()]),
                             hovertemplate="Posición %{x}<br>pLDDT %{y:.0f}<extra></extra>"))
    fig.add_hline(y=70, line_dash="dash", line_color="#8A776D",
                  annotation_text="70: por encima, forma confiable", annotation_position="bottom right")
    fig.update_layout(height=280, margin=dict(t=30, b=40), showlegend=False,
                      xaxis_title="Posición (aminoácido)", yaxis_title="pLDDT", yaxis_range=[0, 100])
    st.plotly_chart(fig, key="estructura_plddt", config={"displayModeBar": False})


def mostrar():
    st.header("La forma de cada proteína en 3D")
    st.markdown(
        "Una proteína es una cadena de aminoácidos que se **pliega** en una forma. Estos modelos "
        "son **predicciones de AlphaFold**, una por cadena, y AlphaFold dice qué tan seguro está "
        "de cada parte (el **pLDDT**). Sirven para ver si una variante cae en una zona bien "
        "plegada, donde un cambio puede desarmar la forma, o en una parte flexible, donde lo que "
        "importa es la secuencia.")

    # 1. Elegir la proteína
    regiones = leer_regiones()
    genes = list(regiones["gen"].unique())
    gen = st.segmented_control("Proteína", genes, default="CD3E" if "CD3E" in genes else genes[0],
                               format_func=lambda g: f"{NOMBRES.get(g, g)} · {g}", key="estructura_gen")
    gen = gen or genes[0]
    regiones_gen = regiones[regiones["gen"] == gen]
    codigo_uniprot = regiones_gen["uniprot"].iloc[0]

    # 2. Buscar el modelo: AF-<código UniProt>-F1-model_v<versión>.pdb (el * acepta cualquier versión)
    encontrados = sorted(CARPETA_ESTRUCTURAS.glob(f"AF-{codigo_uniprot}-F1-model_v*.pdb"))
    if not encontrados:
        st.error(f"No se encontró el modelo de {gen}. Debe haber un archivo "
                 f"`AF-{codigo_uniprot}-F1-model_vX.pdb` en `{CARPETA_ESTRUCTURAS}/`.")
        return
    archivo_pdb = encontrados[-1]   # si hay varias versiones, la más reciente
    pdb, plddt, aminoacidos = leer_modelo(archivo_pdb)

    # El modelo debe medir lo mismo que la proteína en el CSV (si no, isoforma equivocada)
    longitud_csv = regiones_gen["fin"].max()
    if len(plddt) != longitud_csv:
        st.warning(f"El modelo tiene {len(plddt)} aminoácidos, pero según el CSV "
                   f"{gen} mide {longitud_csv}. Revisa que sea la isoforma canónica.")

    # 3. Opciones
    opcion_color, opcion_tirosinas = st.columns([1, 1], vertical_alignment="bottom")
    modo = opcion_color.radio("Colorear por", ["Confianza (pLDDT)", "Regiones del CSV"],
                              horizontal=True, key="estructura_modo")
    mostrar_tirosinas = opcion_tirosinas.checkbox("Resaltar las tirosinas del ITAM",
                                                  key="estructura_tirosinas")

    # 4. El visor y, al lado, cómo leerlo
    visor, lado = st.columns([1.5, 1], gap="large")
    with visor:
        vista = py3Dmol.view(width=620, height=460)
        vista.addModel(pdb, "pdb")
        if modo == "Confianza (pLDDT)":
            for residuo, valor in plddt.items():
                vista.setStyle({"resi": residuo}, {"cartoon": {"color": color_confianza(valor)}})
        else:
            # Todo gris primero, por si queda alguna zona sin anotar
            vista.setStyle({}, {"cartoon": {"color": "#bdbdbd"}})
            for tipo in ORDEN_DE_PINTADO:
                for _, fila in regiones_gen[regiones_gen["tipo"] == tipo].iterrows():
                    posiciones = list(range(fila["inicio"], fila["fin"] + 1))
                    color = COLORES.get(nombre_region(fila), "#bdbdbd")
                    vista.setStyle({"resi": posiciones}, {"cartoon": {"color": color}})

        # Tirosinas canónicas de cada ITAM: las del patrón YxxL/I (tirosina, dos aminoácidos
        # cualquiera y luego leucina o isoleucina). Otras tirosinas del ITAM no se fosforilan.
        tirosinas_itam = []
        for _, fila in regiones_gen[regiones_gen["descripcion"] == "ITAM"].iterrows():
            for residuo in range(fila["inicio"], fila["fin"] + 1):
                if aminoacidos.get(residuo) == "TYR" and aminoacidos.get(residuo + 3) in ("LEU", "ILE"):
                    tirosinas_itam.append(residuo)
        if mostrar_tirosinas:
            # addStyle agrega sin borrar la cinta; "stick" dibuja los átomos como palitos
            vista.addStyle({"resi": tirosinas_itam}, {"stick": {"colorscheme": "magentaCarbon"}})
            for residuo in tirosinas_itam:
                vista.addLabel(f"Y{residuo}",
                               {"fontSize": 14, "fontColor": "black", "backgroundColor": "white",
                                "backgroundOpacity": 0.8},
                               {"resi": residuo, "atom": "OH"})
        vista.setBackgroundColor(fondo_3d())
        vista.zoomTo()
        st.iframe(vista._make_html(), height=480)
        st.caption("Arrastra para girar · rueda o trackpad para acercar. Es la cadena sola, "
                   "sin el resto del complejo.")
    with lado:
        st.html(leyenda_confianza(plddt) if modo == "Confianza (pLDDT)" else leyenda_regiones(regiones_gen))
        st.html(confianza_por_region(regiones_gen, plddt))
        if mostrar_tirosinas:
            st.markdown("**Tirosinas del ITAM:** " + ", ".join(f"Y{r}" for r in tirosinas_itam),
                        help="Las que Lck fosforila. Se buscan en el modelo: tirosinas dentro del "
                             "ITAM seguidas, tres posiciones después, de una L o una I.")

    # 5. La confianza a lo largo de la proteína
    st.subheader("Confianza a lo largo de la proteína")
    st.caption("Las partes plegadas (como el Ig-like y la hélice transmembrana) salen por encima "
               "de 70. Las colas salen bajas: no es un error de AlphaFold, es que son flexibles y "
               "no tienen una sola forma.")
    grafico_plddt(plddt, regiones_gen)

    # 6. Para saber más
    with st.expander("¿Qué es el pLDDT y cómo se usa en el reporte?"):
        st.markdown(
            "- **pLDDT** (0 a 100) es qué tan seguro está AlphaFold de la posición de cada "
            "aminoácido. Usa los mismos 4 colores de la página de AlphaFold.\n"
            "- En el **Reporte**, el visor de cada variante avisa cuando el aminoácido tiene "
            "pLDDT < 70: ahí la forma es solo un apoyo visual.\n"
            "- AlphaFold también da el **PAE**, que dice qué tan seguro está de la posición de una "
            "parte respecto a otra. En las colas citoplasmáticas sale muy incierto: la forma de "
            "\"fideo\" es solo una de muchas posibles.\n"
            "- Hay que citar el artículo de AlphaFold: Jumper et al. (2021), *Nature* 596:583–589.")
    with st.expander("¿Por qué AlphaFold y no una estructura del PDB?"):
        st.markdown(
            "| Fuente | Qué es | Ventaja | Desventaja |\n|---|---|---|---|\n"
            "| **AlphaFold** | Un modelo predicho por proteína | La numeración es la misma de "
            "UniProt, ClinVar y regiones.csv | Muestra cada cadena sola |\n"
            "| **PDB** (ej. 6JXR) | Estructuras experimentales | Se ve el complejo completo | La "
            "numeración y los nombres de las cadenas no siempre coinciden |")
    with st.expander("Cómo se lee el archivo del modelo (formato PDB)"):
        st.markdown(f"Archivo: `{archivo_pdb.name}`. Es texto: cada línea `ATOM` es un átomo, con "
                    "los datos en columnas fijas. AlphaFold guarda el **pLDDT en la columna del "
                    "B-factor**, y por eso el código lo lee con `linea[60:66]`.")
        st.code("ATOM      2  CA  MET A   1   -48.204  11.585  23.268  1.00  44.97   C",
                language=None)
        st.markdown("| Dato | Valor | Significado |\n|---|---|---|\n"
                    "| Átomo | `CA` | Carbono alfa (uno por aminoácido) |\n"
                    "| Aminoácido | `MET` | Metionina |\n"
                    "| Cadena | `A` | La única cadena del modelo |\n"
                    "| Posición | `1` | La misma numeración de UniProt y de regiones.csv |\n"
                    "| x, y, z | `-48.204 11.585 23.268` | Coordenadas, en ångström |\n"
                    "| B-factor | `44.97` | **Aquí AlphaFold guarda el pLDDT** |")


if __name__ == "__main__":   # streamlit run interfaz/ver_estructura.py
    mostrar()
