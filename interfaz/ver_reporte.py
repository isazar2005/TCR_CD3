"""
Reporte de un paciente: se sube un VCF y se ven sus variantes por prioridad.

Toda la lógica (control de calidad, cruce con ClinVar, prioridad) está en
analisis/reporte.py; esta página solo la usa y la muestra.
"""

import sys
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

# Para poder hacer "import reporte" (el script está en analisis/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "analisis"))
import reporte  # noqa: E402

VCF_DE_PRUEBA = Path("datos/ejemplos/paciente_prueba.vcf")

COLORES_PRIORIDAD = {   # para los encabezados de cada grupo
    "Alta": "red", "Media": "orange", "Baja": "green",
    "No evaluable": "gray", "Fuera de los genes": "gray",
}

st.title("Reporte de variantes de un paciente")
st.caption("Sube un VCF en GRCh38 (normalizado con `bcftools norm`). "
           "Usa `analisis/reporte.py`.")
st.info(reporte.AVISO, icon="ℹ️")

if not reporte.VARIANTES_CONOCIDAS.exists():
    st.error(f"No se encontró `{reporte.VARIANTES_CONOCIDAS}`. Primero corre:\n\n"
             "`python analisis/variantes_conocidas.py`")
    st.stop()


# ---------------------------------------------------------------
# 1. Elegir el VCF
# ---------------------------------------------------------------
archivo = st.file_uploader("Archivo VCF", type=["vcf", "gz"])
usar_prueba = st.checkbox(f"Usar el paciente de prueba ({VCF_DE_PRUEBA.name})",
                          value=archivo is None)

if archivo is not None and not usar_prueba:
    nombre, contenido = archivo.name, archivo.getvalue()
elif usar_prueba:
    nombre, contenido = VCF_DE_PRUEBA.name, VCF_DE_PRUEBA.read_bytes()
else:
    st.stop()


# ---------------------------------------------------------------
# 2. Generar el reporte (se guarda en caché: no se repite si el VCF es el mismo)
# ---------------------------------------------------------------
@st.cache_data
def crear_reporte(nombre, contenido):
    """
    generar_reporte() y escribir_markdown() trabajan con archivos, así que el VCF
    subido se guarda en una carpeta temporal. Devuelve la tabla, cuántos alelos se
    descartaron y el texto del reporte en Markdown.
    """
    with tempfile.TemporaryDirectory() as carpeta:
        ruta_vcf = Path(carpeta) / nombre      # conserva .gz si lo tiene
        ruta_vcf.write_bytes(contenido)
        tabla = reporte.generar_reporte(ruta_vcf)
        ruta_md = Path(carpeta) / "reporte.md"
        reporte.escribir_markdown(tabla, ruta_md, nombre)
        descartadas, resumen_genes = tabla.attrs["descartadas"], tabla.attrs["resumen_genes"]
        tabla.attrs = {}   # Streamlit no sabe mostrar una tabla que guarda otra tabla en attrs
        return tabla, descartadas, resumen_genes, ruta_md.read_text(encoding="utf-8")


try:
    tabla, descartadas, resumen_genes, texto_markdown = crear_reporte(nombre, contenido)
except Exception as error:   # VCF mal formado, columnas que faltan, etc.
    st.error(f"No se pudo leer `{nombre}` como VCF: {error}")
    st.stop()


# ---------------------------------------------------------------
# 3. Resumen
# ---------------------------------------------------------------
st.subheader(f"Resumen: `{nombre}`")
columnas = st.columns(4)
columnas[0].metric("Variantes", len(tabla))
columnas[1].metric("Pasan calidad", int((tabla["calidad_ok"] == "PASA").sum()),
                   help=f"FILTER = PASS, QUAL ≥ {reporte.CALIDAD_MINIMA}, "
                        f"DP ≥ {reporte.PROFUNDIDAD_MINIMA}")
columnas[2].metric("En ClinVar", int(tabla["en_clinvar"].sum()))
columnas[3].metric("Prioridad alta", int((tabla["prioridad"] == "Alta").sum()))
if descartadas:
    st.caption(f"Se descartaron {descartadas} alelos que el paciente no tiene "
               "(genotipo 0/0, o el otro ALT de un 0/2).")

nombre_base = nombre.removesuffix(".gz").removesuffix(".vcf")
descarga_csv, descarga_md = st.columns(2)
descarga_csv.download_button("Descargar tabla (.csv)", tabla.to_csv(index=False),
                             file_name=f"reporte_{nombre_base}.csv", mime="text/csv")
descarga_md.download_button("Descargar reporte (.md)", texto_markdown,
                            file_name=f"reporte_{nombre_base}.md", mime="text/markdown")


# ---------------------------------------------------------------
# 4. Interpretación por gen (herencia)
# ---------------------------------------------------------------
if not resumen_genes.empty:
    st.subheader("Interpretación por gen")
    st.caption("Las enfermedades de los 4 genes son autosómicas recesivas: se necesitan las dos "
               "copias del gen alteradas para que aparezca la enfermedad.")
    st.dataframe(resumen_genes[["gen", "enfermedad", "OMIM", "variantes_alta", "interpretacion"]]
                 .rename(columns={"variantes_alta": "variantes Alta", "interpretacion": "interpretación"}),
                 hide_index=True)


# ---------------------------------------------------------------
# 5. Una ficha por variante, agrupadas por prioridad
# ---------------------------------------------------------------
def texto(valor, si_falta="—"):
    return reporte.texto(valor, si_falta)


def ficha(variante):
    """Contenido de la ficha de una variante (dentro de un desplegable)."""
    st.markdown(f"**Motivo:** {variante['motivo']}")
    st.markdown(f"**Calidad:** QUAL {texto(variante['calidad'])} · DP {texto(variante['profundidad'])} · "
                f"{variante['cigosidad']} ({texto(variante['genotipo'])}) → {variante['calidad_ok']}")
    if variante["nota_herencia"]:
        st.warning(f"**Interpretación (herencia):** {variante['nota_herencia']}")
    if variante["enfermedad"]:
        st.markdown(f"**Enfermedad del gen:** {variante['enfermedad']} · "
                    f"[OMIM {variante['OMIM']}](https://omim.org/entry/{variante['OMIM']}) · "
                    f"herencia {variante['herencia'].lower()} (ClinGen: {variante['validez_ClinGen'].lower()})")
    if not variante["en_clinvar"]:
        st.markdown("**ClinVar:** no está. Falta anotar el cambio en la proteína.")
        return
    nucleo = f" · ★ núcleo del ITAM ({variante['nucleo_ITAM']})" if variante["nucleo_ITAM"] else ""
    id_clinvar = int(variante["VariationID"])
    st.markdown(f"**Cambio:** {texto(variante['hgvs_c'])} · {texto(variante['hgvs_p'])} "
                f"({variante['consecuencia']})")
    st.markdown(f"**Región:** {texto(variante['regiones'], 'fuera de las regiones anotadas')}{nucleo}")
    st.markdown(f"**ClinVar:** {variante['ClinicalSignificance']} ({texto(variante['ReviewStatus'])}) · "
                f"[VariationID {id_clinvar}](https://www.ncbi.nlm.nih.gov/clinvar/variation/{id_clinvar}/)")
    st.markdown(f"**Condición asociada:** {texto(variante['PhenotypeList'])}")
    if variante["conservada"]:
        st.markdown(f"**Conservación:** `{reporte.linea_conservacion(variante)}`")


for prioridad in reporte.ORDEN_PRIORIDAD:
    grupo = tabla[tabla["prioridad"] == prioridad]
    if grupo.empty:
        continue
    st.subheader(f":{COLORES_PRIORIDAD[prioridad]}[Prioridad: {prioridad}] ({len(grupo)})")
    for _, variante in grupo.iterrows():
        cambio = texto(variante["hgvs_p"], texto(variante["hgvs_c"], ""))
        titulo = (f"{texto(variante['gen'], '?')} {cambio} · "
                  f"chr{variante['cromosoma']}:{variante['posicion']} {variante['ref']}>{variante['alt']}")
        with st.expander(titulo, expanded=(prioridad == "Alta")):
            ficha(variante)


# ---------------------------------------------------------------
# 6. Tabla completa
# ---------------------------------------------------------------
with st.expander("Tabla completa"):
    st.dataframe(tabla[["prioridad", "gen", "hgvs_p", "hgvs_c", "consecuencia", "regiones",
                        "nucleo_ITAM", "conservada", "aa_ortologos", "ClinicalSignificance", "cigosidad", "calidad",
                        "profundidad", "calidad_ok", "motivo"]],
                 hide_index=True)
