"""
Pruebas del reporte del mapeo (analisis/cobertura.py y su uso en reporte.py),
con la cobertura simulada de datos/ejemplos/ (formato de mosdepth).
"""

import gzip
import shutil

import pandas as pd
import pytest

import cobertura
import reporte

REGIONES = "datos/ejemplos/paciente_prueba.regions.bed"
UMBRALES = "datos/ejemplos/paciente_prueba.thresholds.bed"
VCF = "datos/ejemplos/paciente_prueba.vcf"


@pytest.fixture(scope="module")
def evaluada():
    return cobertura.evaluar(cobertura.leer_mosdepth(REGIONES))


def test_lee_los_29_exones(evaluada):
    exones, _ = evaluada
    assert len(exones) == 29   # 5 + 9 + 7 + 8
    assert exones.groupby("gen").size().to_dict() == {"CD247": 8, "CD3D": 5, "CD3E": 9, "CD3G": 7}
    assert exones["fraccion_10x"].notna().all()   # encontró el archivo de umbrales solo


def test_estado_por_gen(evaluada):
    _, genes = evaluada
    estado = dict(zip(genes["gen"], genes["estado"]))
    assert estado == {"CD3D": "evaluable", "CD3E": "parcial", "CD3G": "evaluable", "CD247": "parcial"}
    cd247 = genes.set_index("gen").loc["CD247"]
    assert cd247["exones_cubiertos"] == "6 de 8"
    assert "exón 2" in cd247["exones_sin_cubrir"] and "exón 3" in cd247["exones_sin_cubrir"]


def test_la_media_puede_esconder_un_hueco(evaluada):
    """CD3E exón 2: 18× de media, pero solo 66 % de las bases con ≥ 10 lecturas."""
    exones, _ = evaluada
    exon_2 = exones[(exones["gen"] == "CD3E") & (exones["exon"] == 2)].iloc[0]
    assert exon_2["profundidad_media"] > cobertura.PROFUNDIDAD_MINIMA
    assert not exon_2["cubierto"]


def test_sin_umbrales_usa_la_media(tmp_path):
    solo_regiones = tmp_path / "otro.regions.bed"
    shutil.copy(REGIONES, solo_regiones)
    exones, genes = cobertura.evaluar(cobertura.leer_mosdepth(solo_regiones))
    assert exones["fraccion_10x"].isna().all()
    assert dict(zip(genes["gen"], genes["estado"]))["CD3E"] == "parcial"   # 18.2 < 20


def test_lee_los_archivos_comprimidos_de_mosdepth(tmp_path):
    for origen, destino in ((REGIONES, "p.regions.bed.gz"), (UMBRALES, "p.thresholds.bed.gz")):
        with open(origen, "rb") as entrada, gzip.open(tmp_path / destino, "wb") as salida:
            salida.write(entrada.read())
    exones, _ = cobertura.evaluar(cobertura.leer_mosdepth(tmp_path / "p.regions.bed.gz"))
    assert len(exones) == 29 and exones["fraccion_10x"].notna().all()


def test_gen_sin_lecturas_y_gen_ausente():
    exones = cobertura.leer_mosdepth(REGIONES)
    exones = exones[exones["gen"] != "CD3G"].copy()        # CD3G no está en el archivo
    exones.loc[exones["gen"] == "CD3D", ["profundidad_media", "fraccion_10x"]] = [1.0, 0.0]
    _, genes = cobertura.evaluar(exones)
    estado = dict(zip(genes["gen"], genes["estado"]))
    assert estado["CD3D"] == "no_evaluable" and estado["CD3G"] == "no_evaluable"


def test_falta_la_columna_10x(tmp_path):
    (tmp_path / "p.regions.bed").write_text(open(REGIONES).read())
    (tmp_path / "p.thresholds.bed").write_text("#chrom\tstart\tend\tregion\t5X\n")
    with pytest.raises(ValueError, match="10X"):
        cobertura.leer_mosdepth(tmp_path / "p.regions.bed")


def test_la_simulacion_guardada_esta_al_dia(tmp_path, monkeypatch):
    monkeypatch.setattr(cobertura, "EJEMPLO", tmp_path / "paciente_prueba")
    cobertura.simular()
    for ruta in (REGIONES, UMBRALES):
        nombre = ruta.split("/")[-1]
        assert (tmp_path / nombre).read_text() == open(ruta).read()


# ---------------------------------------------------------------------------
# En el reporte
# ---------------------------------------------------------------------------
def test_reporte_con_cobertura(tmp_path):
    tabla = reporte.generar_reporte(VCF, ruta_cobertura=REGIONES)
    resumen = tabla.attrs["resumen_genes"].set_index("gen")
    assert resumen.loc["CD3E", "cobertura"] == "Parcial"
    assert resumen.loc["CD3D", "cobertura"] == "Evaluable"
    ruta = tmp_path / "reporte.md"
    reporte.escribir_markdown(tabla, ruta, "paciente_prueba.vcf")
    texto = ruta.read_text()
    assert "## Reporte del mapeo" in texto
    assert "| CD247 | Parcial | 6 de 8 |" in texto   # CD247 sin variantes, pero se reporta


def test_reporte_sin_cobertura_lo_dice(tmp_path):
    tabla = reporte.generar_reporte(VCF)
    ruta = tmp_path / "reporte.md"
    reporte.escribir_markdown(tabla, ruta, "paciente_prueba.vcf")
    assert "No se entregó la cobertura" in ruta.read_text()


def test_portador_con_exones_sin_cubrir(tmp_path):
    """CD3D es portador (1 Alta + 1 Media): si un exón de CD3D tiene poca cobertura,
    la segunda variante podría estar ahí, y la nota de herencia lo avisa."""
    lineas = open(REGIONES).read().splitlines()
    umbrales = open(UMBRALES).read().splitlines()
    exon = "CD3D|ENST00000300692.9|exon3"
    lineas = [l.rsplit("\t", 1)[0] + "\t4.00" if exon in l else l for l in lineas]
    umbrales = ["\t".join(l.split("\t")[:4] + ["0", "0", "0"]) if exon in l else l for l in umbrales]
    (tmp_path / "p.regions.bed").write_text("\n".join(lineas) + "\n")
    (tmp_path / "p.thresholds.bed").write_text("\n".join(umbrales) + "\n")
    tabla = reporte.generar_reporte(VCF, ruta_cobertura=tmp_path / "p.regions.bed")
    altas_cd3d = tabla[(tabla["gen"] == "CD3D") & (tabla["prioridad"] == "Alta")]
    assert altas_cd3d["nota_herencia"].str.contains("podría estar en ellos").all()
    assert "exón 3" in tabla.attrs["resumen_genes"].set_index("gen").loc["CD3D", "explicacion"]
