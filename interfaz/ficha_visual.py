"""
Piezas visuales de la ficha de una variante en el Reporte del paciente.

La idea es mostrar con dibujos lo que antes era texto:
  - etiquetas()          prioridad, cigosidad, calidad, ITAM
  - mapa_proteina()      barra de la proteína con un alfiler en la variante
  - zoom_secuencia()     los aminoácidos vecinos, con el motivo YxxL marcado
  - tarjetas()           ClinVar, gnomAD, Random Forest y el cambio
  - conservacion()       un cuadrito por especie (verde = igual al humano)
  - barra_acmg()         de benigna a patogénica, con una marca donde cae
  - herencia()           las dos copias del cromosoma con las variantes del gen
  - mapa_exones()        para el splicing: los exones, con el sitio afectado marcado
  - visor_3d()           el modelo de AlphaFold con el residuo (o el tramo) resaltado

Casi todas devuelven HTML/SVG como texto (se pueden probar sin abrir la app);
ver_reporte.py las muestra con st.html.
"""

import base64
import math
import re
import sys
from html import escape
from pathlib import Path

import pandas as pd
import py3Dmol
import streamlit as st

from comun import COLORES, fondo_3d, leer_regiones, nombre_region

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "analisis"))
import bayes_acmg  # noqa: E402
import variantes_conocidas  # noqa: E402

ESTRUCTURAS = Path("datos/estructuras")
PLDDT_CONFIABLE = 70   # AlphaFold: ≥ 70 confianza alta, < 70 baja

TRES_A_UNA = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
              "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
              "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
              "Tyr": "Y", "Val": "V", "Ter": "*"}

COLOR_PRIORIDAD = {"Alta": "#d64545", "Media": "#e08a3c", "Baja": "#5a9e6f"}
GRIS = "rgba(128,128,128,0.14)"         # fondo neutro que se ve bien en claro y oscuro
VERDE = "rgba(90,170,110,0.25)"


NOMBRES_BONITOS = {"peptido_senal": "péptido señal", "citoplasmatico": "citoplasmático"}


def bonito(nombre):
    return NOMBRES_BONITOS.get(nombre, nombre)


# Los dibujos SVG van como imagen, y una imagen no cambia de color si la persona cambia
# de tema (claro ↔ oscuro) después de cargarla. Por eso usan colores intermedios que se
# leen sobre los dos fondos (crema y café oscuro), sin transparencias.
TEXTO_DIBUJO = "#8A776D"     # letras: contraste ≥ 3.5 sobre crema y sobre café oscuro
LINEA_DIBUJO = "#A8988F"     # líneas de las copias del cromosoma


def como_imagen(svg):
    """st.html quita las etiquetas <svg>; dentro de una <img> sí se ven.
    'currentColor' no funciona dentro de una imagen: se cambia por un color fijo."""
    svg = svg.replace("currentColor", TEXTO_DIBUJO)
    codigo = base64.b64encode(svg.encode("utf-8")).decode("ascii")
    return f"<img src='data:image/svg+xml;base64,{codigo}' style='width:100%;display:block' alt=''>"


# ---------------------------------------------------------------
# Datos
# ---------------------------------------------------------------
@st.cache_data
def secuencias():
    """{gen: secuencia de la proteína} (FASTA canónico de UniProt)."""
    return variantes_conocidas.leer_secuencias(leer_regiones())[0]


@st.cache_data
def modelo(gen):
    """(texto del PDB, {residuo: pLDDT}) del modelo de AlphaFold, o (None, {})."""
    regiones = leer_regiones()
    uniprot = regiones.loc[regiones["gen"] == gen, "uniprot"]
    archivos = sorted(ESTRUCTURAS.glob(f"AF-{uniprot.iloc[0]}-F1-model_v*.pdb")) if len(uniprot) else []
    if not archivos:
        return None, {}
    pdb = archivos[-1].read_text()
    plddt = {int(l[22:26]): float(l[60:66]) for l in pdb.splitlines()
             if l.startswith("ATOM") and l[12:16].strip() == "CA"}
    return pdb, plddt


def cambio(variante):
    """('L', 152, 'P') a partir de 'p.Leu152Pro'; '*' para Ter, '=' sinónima, 'fs' corrimiento."""
    m = re.match(r"p\.([A-Z][a-z]{2})(\d+)(.*)", str(variante.get("hgvs_p") or ""))
    if not m:
        return None
    original, posicion, resto = m.groups()
    nuevo = resto[:3]
    if resto.startswith("fs") or "fs" in resto:
        nuevo = "fs"
    elif resto == "=":
        nuevo = "="
    else:
        nuevo = TRES_A_UNA.get(nuevo, "?")
    return TRES_A_UNA.get(original, "?"), int(posicion), nuevo


def corto(variante):
    """'L152P' para el diagrama de herencia; si no cambia la proteína, el c."""
    c = cambio(variante)
    if c:
        return f"{c[0]}{c[1]}{c[2]}"
    return str(variante.get("hgvs_c") or "?")


# ---------------------------------------------------------------
# 1. Etiquetas (sintaxis de Streamlit :color-badge[texto])
# ---------------------------------------------------------------
def etiquetas(variante):
    color = {"Alta": "red", "Media": "orange", "Baja": "green"}.get(variante["prioridad"], "gray")
    partes = [f":{color}-badge[Prioridad {variante['prioridad'].lower()}]",
              f":gray-badge[{variante['cigosidad'].capitalize()} {variante['genotipo']}]"]
    if variante["calidad_ok"] == "PASA":
        partes.append(":green-badge[:material/check: Calidad OK]")
    else:
        partes.append(":red-badge[:material/close: No pasa calidad]")
    if variante.get("consecuencia"):
        partes.append(f":blue-badge[{variante['consecuencia']}]")
    if variante.get("nucleo_ITAM"):
        partes.append(f":violet-badge[★ Núcleo del ITAM ({variante['nucleo_ITAM']})]")
    return " ".join(partes)


# ---------------------------------------------------------------
# 2. Mapa de la proteína con un alfiler
# ---------------------------------------------------------------
def mapa_proteina(gen, posicion, color_alfiler, trunca=False, segmento=None):
    """SVG: topología (abajo) y dominios (encima), alfiler en la posición.
    Si la variante corta la proteína (nonsense/frameshift), se sombrea lo que se pierde.
    segmento=(inicio, fin): en vez de un alfiler, marca un tramo (ej. lo que codifica un
    exón que se saltaría por un cambio de splicing)."""
    regiones = leer_regiones()
    regiones = regiones[regiones["gen"] == gen]
    largo = int(regiones["fin"].max())
    ancho = 400
    x = lambda aa: (aa - 1) / largo * ancho
    partes = []
    for _, fila in regiones.iterrows():
        nombre = nombre_region(fila)
        if fila["tipo"] in ("region", "motif") or nombre not in COLORES:
            continue
        es_dominio = fila["tipo"] == "dominio"
        y, alto = (24, 20) if es_dominio else (27, 14)
        partes.append(f"<rect x='{x(fila['inicio']):.1f}' y='{y}' width='{x(fila['fin'] + 1) - x(fila['inicio']):.1f}' "
                      f"height='{alto}' rx='3' fill='{COLORES[nombre]}'><title>{escape(bonito(nombre))} "
                      f"{fila['inicio']}–{fila['fin']}</title></rect>")
    if trunca:
        partes.append(f"<rect x='{x(posicion):.1f}' y='20' width='{ancho - x(posicion):.1f}' height='28' "
                      f"fill='rgba(128,128,128,0.75)'><title>Se pierde</title></rect>")
    if segmento:
        inicio, fin = segmento
        x0, x1 = x(inicio), x(fin + 1)
        partes.append(f"<rect x='{x0:.1f}' y='20' width='{x1 - x0:.1f}' height='28' fill='none' "
                      f"stroke='{color_alfiler}' stroke-width='2.5' stroke-dasharray='5 3' rx='3'/>"
                      f"<text x='{(x0 + x1) / 2:.1f}' y='14' font-size='10' fill='currentColor' "
                      f"text-anchor='middle'>aa {inicio}–{fin}</text>")
        posicion = None
    else:
        px = x(posicion)
        partes.append(f"<line x1='{px:.1f}' y1='8' x2='{px:.1f}' y2='26' stroke='currentColor' stroke-width='1.5'/>"
                      f"<circle cx='{px:.1f}' cy='7' r='5' fill='{color_alfiler}' stroke='white' stroke-width='1.5'/>")
    px = x(posicion) if posicion else ancho / 2
    if px > 22:
        partes.append(f"<text x='0' y='62' font-size='9' fill='currentColor'>1</text>")
    if px < ancho - 22:
        partes.append(f"<text x='{ancho}' y='62' font-size='9' fill='currentColor' "
                      f"text-anchor='end'>{largo}</text>")
    if posicion:
        partes.append(f"<text x='{px:.1f}' y='62' font-size='10' font-weight='bold' fill='currentColor' "
                      f"text-anchor='middle'>{posicion}</text>")
    leyenda = " ".join(
        f"<span style='white-space:nowrap'><span style='color:{COLORES[n]}'>■</span> {escape(bonito(n))}</span>"
        for n in dict.fromkeys(nombre_region(f) for _, f in regiones.iterrows()) if n in COLORES)
    return (f"<div style='font-size:12px;opacity:.65;margin-bottom:2px'>Dónde cae en la proteína "
            f"({largo} aminoácidos)</div>"
            + como_imagen(f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='-6 0 {ancho + 12} 70' "
                          f"font-family='sans-serif'>{''.join(partes)}</svg>") +
            f"<div style='font-size:11px;opacity:.7;line-height:1.6'>{leyenda}</div>")


# ---------------------------------------------------------------
# 3. Zoom a la secuencia
# ---------------------------------------------------------------
def zoom_secuencia(gen, posicion, nuevo, nucleo_itam="", vecinos=4):
    """Los aminoácidos alrededor de la variante. El cambiado va en rojo con el nuevo
    debajo; si toca el núcleo del ITAM, el motivo YxxL/I queda enmarcado."""
    secuencia = secuencias().get(gen, "")
    if not secuencia or posicion > len(secuencia):
        return ""
    motivo = set()
    if nucleo_itam:
        inicio = posicion if nucleo_itam.startswith("Y") else posicion - 3   # Y en +0, L/I en +3
        motivo = set(range(inicio, inicio + 4))
    casillas = []
    for p in range(max(1, posicion - vecinos), min(len(secuencia), posicion + vecinos) + 1):
        letra = secuencia[p - 1]
        borde = "1.5px solid #8e6bbf" if p in motivo else "1.5px solid transparent"
        if p == posicion:
            fondo, color, debajo = "#d64545", "white", f"→ {escape(nuevo)}"
        else:
            fondo, color, debajo = GRIS, "inherit", "&nbsp;"
        casillas.append(
            f"<div style='text-align:center'>"
            f"<div style='width:28px;padding:4px 0;border-radius:5px;background:{fondo};color:{color};"
            f"border:{borde};font-family:monospace;font-size:15px'>{letra}</div>"
            f"<div style='font-size:11px;opacity:.6'>{p}</div>"
            f"<div style='font-size:12px;color:#d64545;font-weight:600'>{debajo}</div></div>")
    nota = (" · <span style='color:#8e6bbf'>▢</span> motivo YxxL/I del ITAM" if motivo else "")
    return (f"<div style='font-size:12px;opacity:.65;margin:10px 0 4px'>Secuencia alrededor{nota}</div>"
            f"<div style='display:flex;gap:3px;flex-wrap:wrap'>{''.join(casillas)}</div>")


# ---------------------------------------------------------------
# 4. Tarjetas
# ---------------------------------------------------------------
CLINVAR_CORTO = {"Pathogenic": "Patogénica", "Likely pathogenic": "Prob. patogénica",
                 "Pathogenic/Likely pathogenic": "Patogénica", "Uncertain significance": "VUS",
                 "Benign": "Benigna", "Likely benign": "Prob. benigna",
                 "Benign/Likely benign": "Benigna",
                 "Conflicting classifications of pathogenicity": "En conflicto"}


def tarjeta(titulo, valor, detalle=""):
    return (f"<div style='background:{GRIS};border-radius:8px;padding:8px 10px'>"
            f"<div style='font-size:12px;opacity:.65'>{titulo}</div>"
            f"<div style='font-size:16px;font-weight:600'>{valor}</div>"
            f"<div style='font-size:11px;opacity:.6'>{detalle}</div></div>")


def tarjetas(variante):
    if variante.get("en_clinvar"):
        clinvar = CLINVAR_CORTO.get(variante["ClinicalSignificance"], escape(str(variante["ClinicalSignificance"])))
        revision = str(variante.get("ReviewStatus") or "")
        detalle = ("panel de expertos" if "expert" in revision else
                   "varios laboratorios" if "multiple" in revision else
                   "un laboratorio" if "single" in revision else "sin criterios")
    else:
        clinvar, detalle = "No está", "anotada con VEP" if variante.get("anotada_con") == "VEP" else ""
    en_gnomad = variante.get("en_gnomad")
    if en_gnomad is None or pd.isna(en_gnomad):
        gnomad, frecuencia = "Sin datos", ""
    elif not en_gnomad:
        gnomad, frecuencia = "No está", "nunca vista"
    else:
        maxima = variante.get("af_max_poblacion") or 0
        gnomad = ("Muy rara" if maxima < bayes_acmg.FRECUENCIA_RARA else
                  "Rara" if maxima < 0.01 else "Frecuente")
        frecuencia = f"máx. {maxima:.4%}"
    piezas = [tarjeta("ClinVar", clinvar, detalle), tarjeta("gnomAD", gnomad, frecuencia)]
    if pd.notna(variante.get("prob_rf")):
        piezas.append(tarjeta("Random Forest", f"{variante['prob_rf']:.2f}", "prob. de ser dañina"))
    m = re.match(r"p\.([A-Z][a-z]{2})\d+([A-Z][a-z]{2}|=|fs)?", str(variante.get("hgvs_p") or ""))
    if m:
        original, nuevo = m.group(1), m.group(2) or "?"
        nuevo = {"Ter": "stop", "=": "igual", "fs": "corrimiento"}.get(nuevo, nuevo)
        detalle = variante.get("tipo_cambio") if pd.notna(variante.get("tipo_cambio")) else variante.get("consecuencia")
        piezas.append(tarjeta("Cambio", f"{original} → {nuevo}", escape(str(detalle or ""))))
    else:
        piezas.append(tarjeta("Cambio", escape(str(variante.get("hgvs_c") or "—")),
                              escape(str(variante.get("consecuencia") or ""))))
    return f"<div style='display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:8px'>{''.join(piezas)}</div>"


# ---------------------------------------------------------------
# 5. Conservación
# ---------------------------------------------------------------
ESPECIES = {"Hs": "humano", "Mm": "ratón", "Rn": "rata", "Bt": "vaca", "Gg": "gallina",
            "Xt": "rana", "Tr": "pez globo"}


def conservacion(variante):
    """Un cuadrito por especie: verde si tiene el mismo aminoácido que el humano."""
    c = cambio(variante)
    ortologos = str(variante.get("aa_ortologos") or "")
    if not c or not ortologos or ortologos == "nan":
        return ""
    humano = c[0]
    casillas = [("Hs", humano)] + [tuple(p.split(":")) for p in ortologos.split() if ":" in p]
    piezas = []
    for especie, letra in casillas:
        fondo = VERDE if letra == humano else GRIS
        piezas.append(f"<div style='text-align:center' title='{ESPECIES.get(especie, especie)}'>"
                      f"<div style='width:30px;padding:4px 0;border-radius:5px;background:{fondo};"
                      f"font-family:monospace;font-size:13px'>{escape(letra)}</div>"
                      f"<div style='font-size:11px;opacity:.6'>{especie}</div></div>")
    iguales = sum(1 for _, l in casillas[1:] if l == humano)
    comparables = sum(1 for _, l in casillas[1:] if l != "-")
    return (f"<div style='font-size:12px;opacity:.65;margin:12px 0 4px'>Conservación: igual en "
            f"{iguales} de {comparables} especies</div>"
            f"<div style='display:flex;gap:4px;flex-wrap:wrap'>{''.join(piezas)}</div>")


# ---------------------------------------------------------------
# 6. Barra ACMG
# ---------------------------------------------------------------
# La barra va en "puntos" de Tavtigian (no en probabilidad): así cada clase tiene un
# ancho parecido y se ve dónde cae. Cortes: ≤ −7 B, −6..−1 PB, 0..5 VUS, 6..9 PP, ≥ 10 P.
ZONAS = [(-9, -6.5, "#4c9be8", "B"), (-6.5, -0.5, "#9ec9f0", "PB"), (-0.5, 5.5, "rgba(128,128,128,0.25)", "VUS"),
         (5.5, 9.5, "#f0a3a3", "PP"), (9.5, 13, "#d64545", "P")]


def puntos_de(probabilidad):
    if probabilidad <= 0:
        return -9
    if probabilidad >= 1:
        return 13
    odds = probabilidad / (1 - probabilidad)
    previa = bayes_acmg.PREVIA / (1 - bayes_acmg.PREVIA)
    return math.log(odds / previa) / math.log(bayes_acmg.FACTOR_POR_PUNTO)


def barra_acmg(variante):
    probabilidad = variante.get("prob_posterior")
    if probabilidad is None or pd.isna(probabilidad) or not variante.get("clase_acmg"):
        return ""
    total = ZONAS[-1][1] - ZONAS[0][0]
    pos = lambda p: (min(max(p, ZONAS[0][0]), ZONAS[-1][1]) - ZONAS[0][0]) / total * 100
    bloques = "".join(f"<div title='{n}' style='width:{(b - a) / total * 100:.2f}%;background:{c};"
                      f"font-size:10px;text-align:center;line-height:14px'>{n}</div>" for a, b, c, n in ZONAS)
    marca = pos(puntos_de(probabilidad))
    evidencia = escape(str(variante.get("evidencia_acmg") or ""))
    return (f"<div style='font-size:12px;opacity:.65;margin:12px 0 4px' title='{evidencia}'>"
            f"ACMG bayesiano: <b>{probabilidad:.2f}</b> · {escape(variante['clase_acmg'])}</div>"
            f"<div style='position:relative'>"
            f"<div style='display:flex;height:14px;border-radius:7px;overflow:hidden'>{bloques}</div>"
            f"<div style='position:absolute;left:calc({marca:.1f}% - 1.5px);top:-4px;width:3px;height:22px;"
            f"background:currentColor;border-radius:2px'></div></div>"
            f"<div style='font-size:11px;opacity:.6;margin-top:4px'>{evidencia}</div>")


# ---------------------------------------------------------------
# 7. Herencia: las dos copias del cromosoma
# ---------------------------------------------------------------
def herencia(variante, tabla):
    """SVG con las dos copias del gen y las variantes de prioridad Alta/Media encima.
    Homocigota: en las dos copias. Con fase (|): en su copia. Sin fase: la de esta
    ficha arriba y las demás abajo, con un '?' (no se sabe si están en la misma)."""
    del_gen = tabla[(tabla["gen"] == variante["gen"]) & tabla["prioridad"].isin(["Alta", "Media"])
                    & (tabla["calidad_ok"] == "PASA")]
    if variante.name not in del_gen.index or not variante.get("enfermedad"):
        return ""
    # Orden en la proteína (de N a C) si todas cambian un aminoácido; si no, en el cromosoma
    columna = "posicion_proteina" if del_gen["posicion_proteina"].notna().all() else "posicion"
    posiciones = del_gen[columna].astype(int)
    minimo, maximo = posiciones.min(), posiciones.max()
    x = lambda p: 60 + (200 if maximo == minimo else (p - minimo) / (maximo - minimo) * 400)
    puntos, sin_fase = [], False
    for _, v in del_gen.iterrows():
        color = COLOR_PRIORIDAD.get(v["prioridad"], "gray")
        if v["cigosidad"] == "homocigota":
            copias = [1, 2]
        elif pd.notna(v.get("copia")):
            copias = [int(v["copia"])]
        else:
            copias = [1] if v.name == variante.name else [2]
            if len(del_gen) > 1:
                sin_fase = True
        for copia in copias:
            puntos.append((x(int(v[columna])), 20 if copia == 1 else 50, color, corto(v),
                           v.name == variante.name))
    figuras = []
    for y, n in [(20, "copia 1"), (50, "copia 2")]:
        figuras.append(f"<text x='0' y='{y + 4}' font-size='10' fill='currentColor'>{n}</text>"
                       f"<line x1='50' y1='{y}' x2='480' y2='{y}' stroke='{LINEA_DIBUJO}' "
                       f"stroke-width='6' stroke-linecap='round'/>")
    for px, py, color, etiqueta, esta in puntos:
        figuras.append(f"<circle cx='{px:.0f}' cy='{py}' r='{6 if esta else 5}' fill='{color}' "
                       f"stroke='{'currentColor' if esta else 'none'}' stroke-width='1.5'/>"
                       f"<text x='{px:.0f}' y='{py - 9}' font-size='10' fill='currentColor' "
                       f"text-anchor='middle'>{escape(etiqueta)}</text>")
    if sin_fase:
        figuras.append("<text x='492' y='40' font-size='14' fill='currentColor'>?</text>")
    resumen = escape(str(variante["enfermedad"]).split("(")[-1].rstrip(")") or "")
    nota = " · fase sin confirmar" if sin_fase else ""
    return (f"<div style='font-size:12px;opacity:.65;margin:12px 0 2px'>Copias del gen "
            f"{escape(variante['gen'])} · herencia recesiva ({resumen}){nota}</div>"
            + como_imagen(f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 510 62' "
                          f"font-family='sans-serif'>{''.join(figuras)}</svg>"))


# ---------------------------------------------------------------
# 8. Splicing: exones del transcrito y lo que se perdería
# ---------------------------------------------------------------
def sitio_de_splicing(variante):
    """(número de exón, 'donador' o 'aceptor', c. del borde del exón) a partir de
    posicion_splicing ('exón 7, donador +2') y del c. ('c.520+2T>C'). None si no aplica."""
    sitio = re.match(r"exón (\d+), (donador|aceptor)", str(variante.get("posicion_splicing") or ""))
    borde = re.match(r"c\.(\d+)[+-]\d+", str(variante.get("hgvs_c") or ""))
    if not sitio or not borde:
        return None
    return int(sitio.group(1)), sitio.group(2), int(borde.group(1))


def aminoacidos_del_exon(gen, numero, lado, borde_c):
    """(primer aa, último aa, largo del exón en bases) que codifica el exón.
    Donador: el exón termina en c.borde; aceptor: empieza en c.borde."""
    exones = variantes_conocidas.leer_exones().get(gen)
    if not exones:
        return None
    largos = {n: fin - inicio + 1 for n, inicio, fin in exones[2]}
    largo = largos.get(numero)
    if not largo:
        return None
    inicio_c, fin_c = (borde_c - largo + 1, borde_c) if lado == "donador" else (borde_c, borde_c + largo - 1)
    largo_proteina = len(secuencias().get(gen, "")) or 10_000
    primero = max(1, math.ceil(max(inicio_c, 1) / 3))
    ultimo = min(largo_proteina, math.ceil(fin_c / 3))
    if ultimo < primero:
        return None
    return primero, ultimo, largo


def mapa_exones(gen, numero, lado, color):
    """SVG: los exones del transcrito MANE (cajas) unidos por intrones (líneas).
    El exón del sitio de splicing va de color, con una marca en el borde afectado."""
    exones = variantes_conocidas.leer_exones().get(gen)
    if not exones:
        return ""
    anchos = {n: max(8.0, math.sqrt(fin - inicio + 1) * 2.2) for n, inicio, fin in exones[2]}
    intron = 14
    escala = min(1.0, 400 / (sum(anchos.values()) + intron * (len(anchos) - 1)))
    partes, xpos = [], 0.0
    for n, _inicio, _fin in exones[2]:
        ancho = anchos[n] * escala
        if xpos > 0:
            partes.append(f"<line x1='{xpos - intron * escala:.1f}' y1='32' x2='{xpos:.1f}' y2='32' "
                          f"stroke='{LINEA_DIBUJO}' stroke-width='2'/>")
        relleno = color if n == numero else LINEA_DIBUJO
        partes.append(f"<rect x='{xpos:.1f}' y='24' width='{ancho:.1f}' height='16' rx='2' fill='{relleno}'/>"
                      f"<text x='{xpos + ancho / 2:.1f}' y='54' font-size='9' fill='currentColor' "
                      f"text-anchor='middle'>{n}</text>")
        if n == numero:
            borde = xpos + ancho if lado == "donador" else xpos
            partes.append(f"<line x1='{borde:.1f}' y1='10' x2='{borde:.1f}' y2='24' stroke='currentColor' "
                          f"stroke-width='1.5'/><circle cx='{borde:.1f}' cy='9' r='5' fill='{color}' "
                          f"stroke='white' stroke-width='1.5'/>")
        xpos += ancho + intron * escala
    return (f"<div style='font-size:12px;opacity:.65;margin-bottom:2px'>Exones del transcrito "
            f"(la marca es el sitio {lado} del exón {numero})</div>"
            + como_imagen(f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='-6 0 {xpos + 6:.0f} 60' "
                          f"font-family='sans-serif'>{''.join(partes)}</svg>"))


# ---------------------------------------------------------------
# 9. Visor 3D (Streamlit; no devuelve HTML)
# ---------------------------------------------------------------
def visor_3d(gen, posicion, etiqueta, segmento=None):
    """Modelo de AlphaFold pintado por regiones, con el residuo en palitos.
    segmento=(inicio, fin): en vez de un residuo, resalta un tramo (en magenta).
    Si el pLDDT es bajo, avisa que la forma no es confiable."""
    pdb, plddt = modelo(gen)
    if segmento:
        tramo = list(range(segmento[0], segmento[1] + 1))
        valores = [plddt[r] for r in tramo if r in plddt]
        if pdb is None or not valores:
            return
        confianza = sum(valores) / len(valores)
        posicion = (segmento[0] + segmento[1]) // 2
    elif pdb is None or posicion not in plddt:
        return
    else:
        confianza = plddt[posicion]
    vista = py3Dmol.view(width=400, height=280)
    vista.addModel(pdb, "pdb")
    vista.setBackgroundColor(fondo_3d())
    vista.setStyle({}, {"cartoon": {"color": "#bdbdbd"}})
    regiones = leer_regiones()
    for tipo in ["peptido_senal", "dominio_topologico", "transmembrana", "dominio"]:
        for _, fila in regiones[(regiones["gen"] == gen) & (regiones["tipo"] == tipo)].iterrows():
            vista.setStyle({"resi": list(range(fila["inicio"], fila["fin"] + 1))},
                           {"cartoon": {"color": COLORES.get(nombre_region(fila), "#bdbdbd")}})
    if segmento:
        vista.setStyle({"resi": tramo}, {"cartoon": {"color": "#c51b8a"}})
        vista.zoomTo({"resi": tramo})
    else:
        vista.addStyle({"resi": posicion}, {"stick": {"colorscheme": "magentaCarbon", "radius": 0.3}})
        vista.zoomTo({"resi": list(range(max(1, posicion - 12), posicion + 13))})
    vista.addLabel(etiqueta, {"fontSize": 12, "fontColor": "black", "backgroundColor": "white",
                              "backgroundOpacity": 0.8}, {"resi": posicion, "atom": "CA"})
    st.iframe(vista._make_html(), height=290)
    que = "en promedio en este tramo" if segmento else "en este residuo"
    if confianza < PLDDT_CONFIABLE:
        st.warning(f"**Solo un apoyo visual.** AlphaFold tiene confianza baja {que} "
                   f"(pLDDT {confianza:.0f} < {PLDDT_CONFIABLE}): la forma que se ve aquí no es "
                   "confiable. Para esta variante cuenta más dónde cae en la secuencia.",
                   icon=":material/visibility:")
    else:
        st.caption(f"Confianza de AlphaFold {que}: pLDDT {confianza:.0f} (alta). "
                   "Es un modelo de la cadena sola, sin el resto del complejo.")
