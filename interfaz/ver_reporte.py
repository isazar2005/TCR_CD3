"""
Reporte de un paciente: se sube un VCF y se ven sus variantes por prioridad.

Toda la lógica (control de calidad, cruce con ClinVar, prioridad) está en
analisis/reporte.py; esta sección solo la usa y la muestra.
Es una sección de la app principal (interfaz/app.py); también se puede abrir sola:
  streamlit run interfaz/ver_reporte.py
"""

import sys
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

# Para poder hacer "import reporte" (el script está en analisis/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "analisis"))
import reporte  # noqa: E402

# Pacientes simulados (datos/ejemplos/)
EJEMPLOS = {
    "Paciente de prueba (variantes de ClinVar)": Path("datos/ejemplos/paciente_prueba.vcf"),
    "Variantes nuevas (no están en ClinVar: usar VEP)": Path("datos/ejemplos/paciente_variantes_nuevas.vcf"),
    "Con fase de lecturas largas (cis / trans)": Path("datos/ejemplos/paciente_fase.vcf"),
}
# Cobertura simulada de los ejemplos (analisis/cobertura.py simular): salida de mosdepth
COBERTURA_EJEMPLOS = {
    "paciente_prueba.vcf": [Path("datos/ejemplos/paciente_prueba.regions.bed"),
                            Path("datos/ejemplos/paciente_prueba.thresholds.bed")],
}

COLORES_PRIORIDAD = {   # para los encabezados de cada grupo
    "Alta": "red", "Media": "orange", "Baja": "green",
    "No evaluable": "gray", "Fuera de los genes": "gray",
}

# ---------------------------------------------------------------
# Generar el reporte (se guarda en caché: no se repite si el VCF es el mismo)
# ---------------------------------------------------------------
@st.cache_data
def crear_reporte(nombre, contenido, usar_vep, poblacion, archivos_cobertura=()):
    """
    generar_reporte() y escribir_markdown() trabajan con archivos, así que el VCF
    subido (y la cobertura, si hay) se guarda en una carpeta temporal. Devuelve la
    tabla, los extras (alelos descartados, interpretación por gen, cobertura...) y el
    texto del reporte en Markdown.
    archivos_cobertura: [(nombre, contenido)] de mosdepth (regions y thresholds).
    """
    with tempfile.TemporaryDirectory() as carpeta:
        ruta_vcf = Path(carpeta) / nombre      # conserva .gz si lo tiene
        ruta_vcf.write_bytes(contenido)
        ruta_cobertura = None
        for nombre_archivo, contenido_archivo in archivos_cobertura:
            (Path(carpeta) / nombre_archivo).write_bytes(contenido_archivo)
            if ".regions.bed" in nombre_archivo:
                ruta_cobertura = Path(carpeta) / nombre_archivo
        tabla = reporte.generar_reporte(ruta_vcf, usar_vep=usar_vep, poblacion=poblacion,
                                        ruta_cobertura=ruta_cobertura)
        ruta_md = Path(carpeta) / "reporte.md"
        reporte.escribir_markdown(tabla, ruta_md, nombre)
        extras = {clave: tabla.attrs.get(clave) for clave in
                  ("descartadas", "resumen_genes", "aviso_vep", "cobertura_genes", "cobertura_exones")}
        tabla.attrs = {}   # Streamlit no sabe mostrar una tabla que guarda otra tabla en attrs
        return tabla, extras, ruta_md.read_text(encoding="utf-8")


# ---------------------------------------------------------------
# Ficha de una variante
# ---------------------------------------------------------------
def texto(valor, si_falta="—"):
    return reporte.texto(valor, si_falta)


def ficha(variante):
    """Contenido de la ficha de una variante (dentro de un desplegable)."""
    st.markdown(f"**Motivo:** {variante['motivo']}")
    st.markdown(f"**Calidad:** QUAL {texto(variante['calidad'])} · DP {texto(variante['profundidad'])} · "
                f"{variante['cigosidad']} ({texto(variante['genotipo'])}) → {variante['calidad_ok']}")
    if reporte.linea_fase(variante):
        st.markdown(f"**Fase:** {reporte.linea_fase(variante)}",
                    help="Con lecturas largas (Clair3, WhatsHap) el genotipo viene con '|' y se sabe "
                         "en qué copia del cromosoma está cada variante. Dos variantes del mismo "
                         "bloque de fase en copias distintas = heterocigoto compuesto.")
    if variante["nota_herencia"]:
        st.warning(f"**Interpretación (herencia):** {variante['nota_herencia']}")
    if variante["enfermedad"]:
        st.markdown(f"**Enfermedad del gen:** {variante['enfermedad']} · "
                    f"[OMIM {variante['OMIM']}](https://omim.org/entry/{variante['OMIM']}) · "
                    f"herencia {variante['herencia'].lower()} (ClinGen: {variante['validez_ClinGen'].lower()})")
    if not variante["anotada_con"]:
        st.markdown("**ClinVar:** no está. Falta anotar el cambio en la proteína "
                    "(activar la casilla de VEP).")
        return
    nucleo = f" · ★ núcleo del ITAM ({variante['nucleo_ITAM']})" if variante["nucleo_ITAM"] else ""
    st.markdown(f"**Cambio:** {texto(variante['hgvs_c'])} · {texto(variante['hgvs_p'])} "
                f"({variante['consecuencia']})")
    st.markdown(f"**Región:** {texto(variante['regiones'], 'fuera de las regiones anotadas')}{nucleo}")
    if variante["en_clinvar"]:
        id_clinvar = int(variante["VariationID"])
        st.markdown(f"**ClinVar:** {variante['ClinicalSignificance']} ({texto(variante['ReviewStatus'])}) · "
                    f"[VariationID {id_clinvar}](https://www.ncbi.nlm.nih.gov/clinvar/variation/{id_clinvar}/)")
        st.markdown(f"**Condición asociada:** {texto(variante['PhenotypeList'])}")
    else:
        st.markdown(f"**VEP** (no está en ClinVar): {reporte.linea_vep(variante)}")
    if reporte.linea_cambio(variante):
        st.markdown(f"**Cambio de aminoácido:** {reporte.linea_cambio(variante)}",
                    help="BLOSUM62: positivo = cambio frecuente en la evolución, negativo = raro. "
                         "Grantham: distancia fisicoquímica, de 5 (L↔I) a 215 (C↔W). "
                         "Random Forest: probabilidad de que el cambio sea patogénico, entrenado con "
                         "las missense de todo ClinVar con el cambio y la región de UniProt "
                         "(no sabe de la conservación ni de la función del ITAM).")
    if variante["conservada"]:
        st.markdown(f"**Conservación:** `{reporte.linea_conservacion(variante)}`")
    if reporte.linea_gnomad(variante):
        st.markdown(f"**Frecuencia en gnomAD:** {reporte.linea_gnomad(variante)}")
    if reporte.linea_acmg(variante):
        st.markdown(f"**ACMG bayesiano:** {reporte.linea_acmg(variante)}",
                    help="Marco bayesiano de ACMG (Tavtigian 2018): parte de un 10 % de probabilidad de ser patogénica y cada evidencia la multiplica (apoyo ×2.08, moderada ×4.33, fuerte ×18.7, muy fuerte ×350). No usa la clasificación de ClinVar ni la conservación, y no cambia la prioridad.")


def mostrar_cobertura(genes, exones):
    """Estado de cada gen según la cobertura de mosdepth, y el detalle por exón."""
    st.subheader("Reporte del mapeo")
    if genes is None:
        st.info("Sin archivo de cobertura: no se sabe qué exones quedaron sin lecturas. Que un gen "
                "no tenga variantes no quiere decir que se haya podido mirar.", icon="ℹ️")
        return
    cobertura = reporte.cobertura
    st.caption(f"Un exón está cubierto si ≥ {cobertura.FRACCION_MINIMA:.0%} de sus bases tiene "
               f"≥ {cobertura.PROFUNDIDAD_MINIMA} lecturas. Exones del transcrito MANE Select.")
    columnas = st.columns(len(genes))
    for columna, (_, g) in zip(columnas, genes.iterrows()):
        columna.metric(g["gen"], cobertura.ESTADOS[g["estado"]],
                       f"{g['exones_cubiertos']} exones · {g['profundidad_media']:.0f}×",
                       delta_color="off")
    for _, g in genes[genes["estado"] != "evaluable"].iterrows():
        st.warning(f"**{g['gen']}:** {g['conclusion']} Exones: {g['exones_sin_cubrir']}.", icon="⚠️")
    with st.expander("Cobertura por exón"):
        st.dataframe(exones.assign(fraccion_10x=exones["fraccion_10x"].round(3))
                     [["gen", "exon", "cromosoma", "inicio", "fin", "profundidad_media",
                       "fraccion_10x", "cubierto"]]
                     .rename(columns={"exon": "exón", "profundidad_media": "profundidad media",
                                      "fraccion_10x": "bases ≥ 10×"}),
                     hide_index=True)


def mostrar():
    st.header("Reporte de variantes de un paciente")
    st.caption("Sube un VCF en GRCh38 (normalizado con `bcftools norm`). "
               "Usa `analisis/reporte.py`.")
    st.info(reporte.AVISO, icon="ℹ️")

    if not reporte.VARIANTES_CONOCIDAS.exists():
        st.error(f"No se encontró `{reporte.VARIANTES_CONOCIDAS}`. Primero corre:\n\n"
                 "`python analisis/variantes_conocidas.py`")
        return

    # ---------------------------------------------------------------
    # 1. Elegir el VCF
    # ---------------------------------------------------------------
    # Si se sube un archivo se usa ese; si no, uno de los pacientes simulados
    archivo = st.file_uploader("Archivo VCF", type=["vcf", "gz"], key="reporte_archivo")
    if archivo is not None:
        nombre, contenido = archivo.name, archivo.getvalue()
    else:
        ejemplo = st.selectbox("…o usa un paciente simulado", list(EJEMPLOS), key="reporte_ejemplo")
        nombre, contenido = EJEMPLOS[ejemplo].name, EJEMPLOS[ejemplo].read_bytes()

    # Cobertura (opcional): los 2 archivos de mosdepth. Los ejemplos traen una simulada
    subidos = st.file_uploader(
        "Cobertura por exón (opcional): `.regions.bed.gz` y `.thresholds.bed.gz` de mosdepth",
        type=["bed", "gz"], accept_multiple_files=True, key="reporte_cobertura",
        help="mosdepth --by exones_MANE_GRCh38.bed --thresholds 10,20,30 -n paciente paciente.bam")
    if subidos:
        archivos_cobertura = tuple((a.name, a.getvalue()) for a in subidos)
    elif archivo is None and nombre in COBERTURA_EJEMPLOS:
        archivos_cobertura = tuple((r.name, r.read_bytes()) for r in COBERTURA_EJEMPLOS[nombre] if r.exists())
        st.caption("Se usa la cobertura **simulada** del ejemplo (analisis/cobertura.py simular).")
    else:
        archivos_cobertura = ()

    usar_vep = st.checkbox("Anotar con VEP las variantes que no están en ClinVar (API de Ensembl)",
                           help=reporte.vep.AVISO_PRIVACIDAD, key="reporte_vep")
    if usar_vep:
        st.warning(reporte.vep.AVISO_PRIVACIDAD, icon="⚠️")
    opciones = {"": "(sin especificar)", **reporte.poblaciones.POBLACIONES}
    opciones.pop("ami")   # amish: casi sin datos en estos genes
    poblacion = st.selectbox(
        "Población de origen del paciente (opcional)", list(opciones), format_func=opciones.get,
        key="reporte_poblacion",
        help="Grupo de ancestría de gnomAD. Si el paciente es portador, se calcula el riesgo para "
             "sus hijos con una pareja de la misma población. No se guarda ni se envía a ningún lado.")

    # 2. Generar el reporte (con caché)
    try:
        tabla, extras, texto_markdown = crear_reporte(nombre, contenido, usar_vep, poblacion or None,
                                                      archivos_cobertura)
    except Exception as error:   # VCF mal formado, columnas que faltan, etc.
        st.error(f"No se pudo leer `{nombre}` como VCF: {error}")
        return
    descartadas, resumen_genes = extras["descartadas"], extras["resumen_genes"]
    if extras["aviso_vep"]:
        st.warning(extras["aviso_vep"])

    # ---------------------------------------------------------------
    # 3. Resumen
    # ---------------------------------------------------------------
    st.subheader(f"Resumen: `{nombre}`")
    columnas = st.columns(4)
    columnas[0].metric("Variantes", len(tabla))
    columnas[1].metric("Pasan calidad", int((tabla["calidad_ok"] == "PASA").sum()),
                       help=f"FILTER = PASS, QUAL ≥ {reporte.CALIDAD_MINIMA}, "
                            f"DP ≥ {reporte.PROFUNDIDAD_MINIMA}")
    columnas[2].metric("En ClinVar", int(tabla["en_clinvar"].sum()),
                       help=f"Anotadas con VEP: {int((tabla['anotada_con'] == 'VEP').sum())}")
    columnas[3].metric("Prioridad alta", int((tabla["prioridad"] == "Alta").sum()))
    if descartadas:
        st.caption(f"Se descartaron {descartadas} alelos que el paciente no tiene "
                   "(genotipo 0/0, o el otro ALT de un 0/2).")

    nombre_base = nombre.removesuffix(".gz").removesuffix(".vcf")
    descarga_csv, descarga_md = st.columns(2)
    descarga_csv.download_button("Descargar tabla (.csv)", tabla.to_csv(index=False),
                                 file_name=f"reporte_{nombre_base}.csv", mime="text/csv", key="reporte_descarga_csv")
    descarga_md.download_button("Descargar reporte (.md)", texto_markdown,
                                file_name=f"reporte_{nombre_base}.md", mime="text/markdown", key="reporte_descarga_md")

    # ---------------------------------------------------------------
    # 4. Reporte del mapeo (cobertura)
    # ---------------------------------------------------------------
    mostrar_cobertura(extras.get("cobertura_genes"), extras.get("cobertura_exones"))

    # ---------------------------------------------------------------
    # 5. Interpretación por gen (herencia)
    # ---------------------------------------------------------------
    if not resumen_genes.empty:
        st.subheader("Interpretación por gen")
        st.caption("Las enfermedades de los 4 genes son autosómicas recesivas: se necesitan las dos "
                   "copias del gen alteradas para que aparezca la enfermedad.")
        columnas = ["gen", "enfermedad", "OMIM", "variantes_alta", "interpretacion"]
        if "cobertura" in resumen_genes:
            columnas.append("cobertura")
        if "riesgo_familiar" in resumen_genes:
            columnas.append("riesgo_familiar")
            st.caption("Riesgo familiar: si la pareja es de la misma población (frecuencias de gnomAD; "
                       "ver la pestaña Poblaciones).")
        st.dataframe(resumen_genes[columnas]
                     .rename(columns={"variantes_alta": "variantes Alta", "interpretacion": "interpretación",
                                      "riesgo_familiar": "riesgo familiar"}),
                     hide_index=True)

    # ---------------------------------------------------------------
    # 6. Una ficha por variante, agrupadas por prioridad
    # ---------------------------------------------------------------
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
                            "nucleo_ITAM", "blosum62", "grantham", "tipo_cambio", "prob_rf", "clase_acmg", "prob_posterior", "conservada", "aa_ortologos", "ClinicalSignificance", "cigosidad", "calidad",
                            "profundidad", "calidad_ok", "motivo"]],
                     hide_index=True)


if __name__ == "__main__":   # streamlit run interfaz/ver_reporte.py
    mostrar()
