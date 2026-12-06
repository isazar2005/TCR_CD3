#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Clasifica variantes por proximidad/afectación de regiones de splicing
usando coordenadas de exones MANE Select en GRCh38.

Ejecutar desde la raíz de Proyecto_Bioinfo:
    conda activate bioinfo
    python src/clasificar_splicing_mane.py

No modifica los archivos originales. Genera copias anotadas en results/entrega/.
No procesa VUS: respeta la división de trabajo del proyecto.
"""

from pathlib import Path
import pandas as pd

ROOT = Path.cwd()
DATA = ROOT / "data"
RESULTS = ROOT / "results"
CLIN = RESULTS / "variantes_clinicas"
DELIVERY = RESULTS / "entrega"
DELIVERY.mkdir(parents=True, exist_ok=True)

ASSEMBLY = "GRCh38"

# Coordenadas obtenidas del endpoint Ensembl REST lookup/id/{transcript}?expand=1.
# Las coordenadas son 1-based e inclusivas.
MANE = {
    "CD3D": {
        "chromosome": "11",
        "strand": -1,
        "refseq": "NM_000732.6",
        "ensembl": "ENST00000300692.9",
        "exons": [
            (118342553, 118342705),
            (118340375, 118340593),
            (118339775, 118339906),
            (118339451, 118339494),
            (118339075, 118339227),
        ],
    },
    "CD3E": {
        "chromosome": "11",
        "strand": 1,
        "refseq": "NM_000733.4",
        "ensembl": "ENST00000361763.9",
        "exons": [
            (118304730, 118304776),
            (118304894, 118305001),
            (118307288, 118307308),
            (118308427, 118308441),
            (118312153, 118312170),
            (118312618, 118312866),
            (118313707, 118313874),
            (118314448, 118314494),
            (118315486, 118316173),
        ],
    },
    "CD3G": {
        "chromosome": "11",
        "strand": 1,
        "refseq": "NM_000073.3",
        "ensembl": "ENST00000532917.3",
        "exons": [
            (118344344, 118344478),
            (118349027, 118349050),
            (118349743, 118349970),
            (118350552, 118350683),
            (118351628, 118351671),
            (118352404, 118352487),
            (118353119, 118355161),
        ],
    },
    "CD247": {
        "chromosome": "1",
        "strand": -1,
        "refseq": "NM_198053.3",
        "ensembl": "ENST00000362089.10",
        "exons": [
            (167518408, 167518529),
            (167440664, 167440767),
            (167439344, 167439400),
            (167438570, 167438650),
            (167435399, 167435434),
            (167434020, 167434076),
            (167433024, 167433059),
            (167430640, 167431746),
        ],
    },
}

def write_exon_reference():
    rows = []
    for gene, info in MANE.items():
        for rank, (start, end) in enumerate(info["exons"], start=1):
            rows.append({
                "Assembly": ASSEMBLY,
                "Gene": gene,
                "Chromosome": info["chromosome"],
                "Strand": info["strand"],
                "Exon_rank_transcript": rank,
                "Start_GRCh38": start,
                "End_GRCh38": end,
                "RefSeq_MANE": info["refseq"],
                "Ensembl_MANE": info["ensembl"],
            })
    out = DATA / "reference" / "exones_MANE_GRCh38.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    exon_df = pd.DataFrame(rows)
    exon_df.to_csv(out, sep="\t", index=False)

    # BED usa coordenadas 0-based y end exclusivo:
    # start_BED = start_GRCh38 - 1; end_BED = end_GRCh38.
    bed_rows = []
    for row in rows:
        bed_rows.append({
            "chrom": "chr" + str(row["Chromosome"]),
            "start0": int(row["Start_GRCh38"]) - 1,
            "end0": int(row["End_GRCh38"]),
            "name": f'{row["Gene"]}|{row["Ensembl_MANE"]}|exon{row["Exon_rank_transcript"]}',
            "score": 0,
            "strand": "+" if int(row["Strand"]) == 1 else "-",
        })
    bed_df = pd.DataFrame(bed_rows).sort_values(["chrom", "start0"])
    bed_out = DATA / "reference" / "exones_MANE_GRCh38.bed"
    bed_df.to_csv(bed_out, sep="\t", index=False, header=False)
    print("BED generado en:", bed_out.relative_to(ROOT))
    return out

def as_int(value):
    try:
        text = str(value).strip()
        if not text or text.lower() in {"na", "nan", "none", "-", "."}:
            return None
        return int(float(text))
    except (TypeError, ValueError):
        return None

def build_features(gene):
    info = MANE[gene]
    strand = info["strand"]
    canonical = {}
    intronic_region = {}
    exonic_edge = {}
    boundaries = []

    for rank, (start, end) in enumerate(info["exons"], start=1):
        # Sitio donador: intrón inmediatamente después del extremo 3' del exón.
        donor_edge = end if strand == 1 else start
        for offset in range(1, 9):
            genomic = donor_edge + offset if strand == 1 else donor_edge - offset
            label = f"exon{rank}:donor:+{offset}"
            (canonical if offset <= 2 else intronic_region)[genomic] = label

        # Sitio aceptor: intrón inmediatamente antes del extremo 5' del exón.
        acceptor_edge = start if strand == 1 else end
        for offset in range(1, 9):
            genomic = acceptor_edge - offset if strand == 1 else acceptor_edge + offset
            label = f"exon{rank}:acceptor:-{offset}"
            (canonical if offset <= 2 else intronic_region)[genomic] = label

        # 1-3 bases exónicas adyacentes a cada límite.
        for distance in range(1, 4):
            donor_exonic = (
                end - (distance - 1) if strand == 1
                else start + (distance - 1)
            )
            acceptor_exonic = (
                start + (distance - 1) if strand == 1
                else end - (distance - 1)
            )
            exonic_edge[donor_exonic] = f"exon{rank}:exonic_donor:{distance}"
            exonic_edge[acceptor_exonic] = f"exon{rank}:exonic_acceptor:{distance}"

        boundaries.append((start, end, rank))

    return canonical, intronic_region, exonic_edge, boundaries

FEATURES = {gene: build_features(gene) for gene in MANE}

def classify_row(row):
    gene = str(row.get("GeneSymbol", row.get("Gene", row.get("Gen", "")))).strip()
    if gene not in MANE:
        return empty_annotation("gen_no_reconocido")

    start = as_int(row.get("Start", row.get("Start_GRCh38", "")))
    stop = as_int(row.get("Stop", row.get("End", row.get("Stop_GRCh38", ""))))
    chrom = str(row.get("Chromosome", row.get("chromosome", ""))).strip()
    if start is None or stop is None:
        return empty_annotation("coordenadas_ausentes_o_invalidas", gene)
    if start > stop:
        start, stop = stop, start

    info = MANE[gene]
    gene_min = min(x[0] for x in info["exons"])
    gene_max = max(x[1] for x in info["exons"])
    if chrom and chrom not in {info["chromosome"], "chr" + info["chromosome"]}:
        return empty_annotation(
            "cromosoma_no_coincide_con_MANE", gene,
            gene_min=gene_min, gene_max=gene_max
        )

    canonical, intronic_region, exonic_edge, boundaries = FEATURES[gene]
    interval_len = stop - start + 1

    canonical_hits = [p for p in canonical if start <= p <= stop]
    region_hits = [p for p in intronic_region if start <= p <= stop]
    edge_hits = [p for p in exonic_edge if start <= p <= stop]

    # Contar bases exónicas afectadas (los exones no se solapan).
    exon_hits = []
    exon_bases = 0
    for exon_start, exon_end, rank in boundaries:
        overlap_start = max(start, exon_start)
        overlap_end = min(stop, exon_end)
        if overlap_start <= overlap_end:
            count = overlap_end - overlap_start + 1
            exon_bases += count
            exon_hits.append(str(rank))

    # Un intervalo cruza un límite si incluye al menos una base exónica
    # y la base inmediatamente intrónica al otro lado del borde.
    crosses = False
    for exon_start, exon_end, _rank in boundaries:
        if (start <= exon_start - 1 and stop >= exon_start) or \
           (start <= exon_end and stop >= exon_end + 1):
            crosses = True
            break

    overlaps_transcript_span = not (stop < gene_min or start > gene_max)
    fully_within_transcript_span = start >= gene_min and stop <= gene_max
    span_overlap_start = max(start, gene_min)
    span_overlap_end = min(stop, gene_max)
    transcript_span_bases = (
        max(0, span_overlap_end - span_overlap_start + 1)
        if overlaps_transcript_span else 0
    )
    # Solo contamos como intrónicas las bases dentro del intervalo genómico
    # cubierto por el transcrito MANE, no las bases flanqueantes externas.
    intronic_bases = max(0, transcript_span_bases - exon_bases)

    # Prioridad acordada: sitio canónico > cruce de borde > región de splicing
    # > intrónica profunda > exónica alejada. El booleano de cruce se conserva
    # independientemente, incluso cuando prevalece sitio_canonico.
    if canonical_hits:
        category = "sitio_canonico"
        reason = ""
    elif crosses:
        category = "cruza_borde"
        reason = ""
    elif region_hits or edge_hits:
        category = "region_splicing"
        reason = ""
    elif exon_bases == 0 and intronic_bases == interval_len and fully_within_transcript_span:
        category = "intronica_profunda"
        reason = ""
    elif exon_bases == interval_len and exon_bases > 0:
        category = "no_aplica"
        reason = ""
    else:
        category = "no_asignable"
        if stop < gene_min or start > gene_max:
            reason = "fuera_intervalo_genomico_del_transcrito_MANE"
        elif not overlaps_transcript_span:
            reason = "sin_solapamiento_con_intervalo_del_transcrito_MANE"
        elif not fully_within_transcript_span:
            reason = "variante_extiende_fuera_del_intervalo_genomico_del_transcrito_MANE"
        else:
            reason = "intervalo_no_clasificable_con_las_reglas_aplicadas"

    details = []
    details.extend(canonical[p] for p in sorted(canonical_hits))
    details.extend(intronic_region[p] for p in sorted(region_hits))
    details.extend(exonic_edge[p] for p in sorted(edge_hits))
    details = list(dict.fromkeys(details))

    distance = 0
    if stop < gene_min:
        distance = gene_min - stop
    elif start > gene_max:
        distance = start - gene_max

    return {
        "Clasificacion_splicing": category,
        "Motivo_no_asignable": reason,
        "Cruza_borde_exon_intron": "Sí" if crosses else "No",
        "Posicion_splicing": " | ".join(details),
        "Transcrito_RefSeq_MANE": info["refseq"],
        "Transcrito_Ensembl_MANE": info["ensembl"],
        "Ensamblado_splicing": ASSEMBLY,
        "Limite_minimo_transcrito_MANE_GRCh38": gene_min,
        "Limite_maximo_transcrito_MANE_GRCh38": gene_max,
        "Distancia_intervalo_transcrito_MANE_bp": distance,
        "Exones_afectados": ",".join(exon_hits),
        "Bases_exon_afectadas": exon_bases,
        "Bases_intrónicas_en_intervalo": intronic_bases,
    }

def empty_annotation(reason, gene="", gene_min="", gene_max=""):
    info = MANE.get(gene, {})
    return {
        "Clasificacion_splicing": "no_asignable",
        "Motivo_no_asignable": reason,
        "Cruza_borde_exon_intron": "No evaluable",
        "Posicion_splicing": "",
        "Transcrito_RefSeq_MANE": info.get("refseq", ""),
        "Transcrito_Ensembl_MANE": info.get("ensembl", ""),
        "Ensamblado_splicing": ASSEMBLY,
        "Limite_minimo_transcrito_MANE_GRCh38": gene_min,
        "Limite_maximo_transcrito_MANE_GRCh38": gene_max,
        "Distancia_intervalo_transcrito_MANE_bp": "",
        "Exones_afectados": "",
        "Bases_exon_afectadas": "",
        "Bases_intrónicas_en_intervalo": "",
    }

ANNOTATION_COLUMNS = [
    "Clasificacion_splicing",
    "Motivo_no_asignable",
    "Cruza_borde_exon_intron",
    "Posicion_splicing",
    "Transcrito_RefSeq_MANE",
    "Transcrito_Ensembl_MANE",
    "Ensamblado_splicing",
    "Limite_minimo_transcrito_MANE_GRCh38",
    "Limite_maximo_transcrito_MANE_GRCh38",
    "Distancia_intervalo_transcrito_MANE_bp",
    "Exones_afectados",
    "Bases_exon_afectadas",
    "Bases_intrónicas_en_intervalo",
]

def annotate_file(path, output_name, category_label):
    if not path.exists():
        print(f"AVISO: no se encontró {path.relative_to(ROOT)}; se omite.")
        return None

    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
    if "GeneSymbol" not in df.columns and "Gene" not in df.columns and "Gen" not in df.columns:
        raise ValueError(f"{path.name}: no encuentro columna GeneSymbol/Gene/Gen.")
    if "Start" not in df.columns or "Stop" not in df.columns:
        raise ValueError(f"{path.name}: se requieren las columnas Start y Stop.")
    if "Chromosome" not in df.columns:
        raise ValueError(f"{path.name}: se requiere la columna Chromosome.")

    annotations = pd.DataFrame([classify_row(row) for row in df.to_dict("records")])
    result = pd.concat([df.reset_index(drop=True), annotations], axis=1)
    out = DELIVERY / output_name
    result.to_csv(out, sep="\t", index=False)

    summary = result["Clasificacion_splicing"].value_counts().to_dict()
    print(f"\n{category_label}: {len(result)} variantes")
    for label in [
        "sitio_canonico", "region_splicing", "cruza_borde",
        "intronica_profunda", "no_aplica", "no_asignable"
    ]:
        print(f"  {label}: {summary.get(label, 0)}")
    if (result["Clasificacion_splicing"] == "no_asignable").any():
        print("  Motivos no asignables:")
        print(
            result.loc[result["Clasificacion_splicing"] == "no_asignable",
                       "Motivo_no_asignable"].value_counts().to_string()
        )
    print("  Archivo:", out.relative_to(ROOT))
    return result

def main():
    exon_file = write_exon_reference()
    print("Coordenadas MANE guardadas en:", exon_file.relative_to(ROOT))

    pat_path = CLIN / "variantes_patogenicas_clasificadas.tsv"
    ben_path = CLIN / "variantes_benignas_GRCh38.tsv"

    pat = annotate_file(
        pat_path,
        "variantes_patogenicas_clasificadas_splicing_MANE.tsv",
        "PATOGÉNICAS"
    )
    ben = annotate_file(
        ben_path,
        "variantes_benignas_splicing_MANE.tsv",
        "BENIGNAS"
    )

    # Actualiza una copia de la tabla sin cambio proteico directo,
    # pero excluye VUS para respetar la división de trabajo.
    not_direct_path = DELIVERY / "variantes_sin_cambio_proteico_directo.tsv"
    if not_direct_path.exists():
        nd = pd.read_csv(not_direct_path, sep="\t", dtype=str, keep_default_na=False)
        nd = nd[nd.get("Categoria", pd.Series(dtype=str)).isin(["Patogenicas", "Benignas"])].copy()

        maps = []
        for frame in (pat, ben):
            if frame is None:
                continue
            gene_col = "GeneSymbol" if "GeneSymbol" in frame.columns else "Gene"
            id_col = "VariationID"
            extra_cols = [c for c in ["Tipo_variante", "Posible_efecto_empalme", "Type"] if c in frame.columns]
            keep = [gene_col, id_col] + ANNOTATION_COLUMNS + extra_cols
            temp = frame[keep].copy().rename(columns={gene_col: "Gen", "Type": "Tipo_variante_ClinVar"})
            maps.append(temp)

        if maps and "Gen" in nd.columns and "VariationID" in nd.columns:
            mapping = pd.concat(maps, ignore_index=True).drop_duplicates(["Gen", "VariationID"])
            nd = nd.drop(columns=[c for c in ANNOTATION_COLUMNS if c in nd.columns], errors="ignore")
            nd = nd.merge(mapping, on=["Gen", "VariationID"], how="left")
            nd.to_csv(
                DELIVERY / "variantes_sin_cambio_proteico_directo_patogenicas_benignas_splicing.tsv",
                sep="\t", index=False
            )
            print("\nCopia filtrada de variantes sin cambio proteico directo generada (sin VUS).")

    # Resumen conjunto de las categorías procesadas.
    summaries = []
    for label, frame in [("Patogenicas", pat), ("Benignas", ben)]:
        if frame is None:
            continue
        counts = frame["Clasificacion_splicing"].value_counts()
        for category, count in counts.items():
            summaries.append({
                "Categoria_clinica": label,
                "Clasificacion_splicing": category,
                "Numero_variantes": int(count),
            })
    if summaries:
        pd.DataFrame(summaries).to_csv(
            DELIVERY / "resumen_splicing_MANE.tsv", sep="\t", index=False
        )

    reasons = []
    for label, frame in [("Patogenicas", pat), ("Benignas", ben)]:
        if frame is None:
            continue
        subset = frame[frame["Clasificacion_splicing"] == "no_asignable"]
        if not subset.empty:
            for reason, count in subset["Motivo_no_asignable"].value_counts().items():
                reasons.append({
                    "Categoria_clinica": label,
                    "Motivo_no_asignable": reason,
                    "Numero_variantes": int(count),
                })
    if reasons:
        pd.DataFrame(reasons).to_csv(
            DELIVERY / "motivos_no_asignables_splicing_MANE.tsv", sep="\t", index=False
        )

    print("\nProceso terminado. Los archivos originales no fueron modificados.")
    print("No se procesaron variantes VUS.")

if __name__ == "__main__":
    main()
