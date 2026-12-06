#!/usr/bin/env python3
"""
Consolida la entrega de Bioinformática desde los TSV ya generados en el proyecto.
Ejecutar desde la carpeta raíz Proyecto_Bioinfo:
    python src/consolidar_entrega_bioinformatica.py

Genera:
  results/entrega/tabla_maestra_variantes.tsv
  results/entrega/base_controles_FPCB.tsv
  results/entrega/variantes_sin_cambio_proteico_directo.tsv
  results/entrega/resumen_entrega.tsv
"""
from pathlib import Path
import re
import sys
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "results" / "entrega"
OUT.mkdir(parents=True, exist_ok=True)

FILES = {
    "Patogenicas": ROOT / "results/variantes_clinicas/variantes_patogenicas_GRCh38.tsv",
    "Benignas": ROOT / "results/variantes_clinicas/variantes_benignas_GRCh38.tsv",
    "VUS": ROOT / "results/variantes_clinicas/variantes_VUS_GRCh38.tsv",
}
REGIONS = ROOT / "results/variantes_clinicas/variantes_anotadas_regiones.tsv"
CONSERVATION = ROOT / "results/conservacion/comparacion_tres_clases_variantes.tsv"
PHENOTYPES = ROOT / "results/variantes_clinicas/fenotipos_por_variante.tsv"
FASTA_DIR = ROOT / "data/reference"

AA3 = {
    "Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E",
    "Gly":"G","His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F",
    "Pro":"P","Ser":"S","Thr":"T","Trp":"W","Tyr":"Y","Val":"V"
}
AA1 = set(AA3.values()) | {"*"}

def read_tsv(path, label):
    if not path.exists():
        raise FileNotFoundError(f"No encuentro {path.relative_to(ROOT)} ({label})")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, low_memory=False)

def choose(df, candidates, required=False):
    for c in candidates:
        if c in df.columns:
            return c
    if required:
        raise ValueError(f"Falta una columna entre {candidates}. Columnas disponibles: {list(df.columns)}")
    return None

def clean(x):
    return str(x).strip() if x is not None else ""

def parse_protein(hgvs):
    # Busca notación HGVS p. en cualquier parte de la cadena.
    m = re.search(r"p\.([A-Z][a-z]{2})(\d+)(Ter|[A-Z][a-z]{2}|fs|del|dup|ins|=)", str(hgvs))
    if not m:
        return "", "", "", ""
    ref3, pos, alt3 = m.groups()
    ref = AA3.get(ref3, "")
    if alt3 in AA3:
        alt = AA3[alt3]
        consequence = "missense"
    elif alt3 == "Ter":
        alt = "*"
        consequence = "nonsense/stop-gain"
    elif alt3 == "fs":
        alt = "FS"
        consequence = "frameshift"
    elif alt3 == "=":
        alt = ref
        consequence = "sinónima"
    else:
        alt = alt3
        consequence = "indel/in-frame"
    return pos, ref, alt, consequence

def read_reference(gene):
    try:
        from Bio import SeqIO
    except ImportError:
        return ""
    files = sorted(FASTA_DIR.glob(f"{gene}_*.fasta"))
    if not files:
        return ""
    records = list(SeqIO.parse(str(files[0]), "fasta"))
    return str(records[0].seq) if records else ""

# 1) Leer y normalizar las tres clases clínicas
frames = []
for category, path in FILES.items():
    d = read_tsv(path, category)
    gene_col = choose(d, ["GeneSymbol", "Gene"], True)
    id_col = choose(d, ["VariationID"], True)
    name_col = choose(d, ["Name", "Variant"], True)
    sig_col = choose(d, ["ClinicalSignificance", "Clinical significance"])
    type_col = choose(d, ["Type"])
    phenotype_col = choose(d, ["PhenotypeList"])
    review_col = choose(d, ["ReviewStatus"])
    submit_col = choose(d, ["NumberSubmitters"])
    rcv_col = choose(d, ["RCVaccession"])
    origin_col = choose(d, ["OriginSimple", "Origin"])

    x = pd.DataFrame({
        "Categoria": category,
        "Gen": d[gene_col].map(clean),
        "VariationID": d[id_col].map(clean),
        "HGVS": d[name_col].map(clean),
        "Clasificacion_clinica": d[sig_col].map(clean) if sig_col else "",
        "Tipo_variante_ADN": d[type_col].map(clean) if type_col else "",
        "PhenotypeList_original": d[phenotype_col].map(clean) if phenotype_col else "",
        "RCVaccession_original": d[rcv_col].map(clean) if rcv_col else "",
        "ReviewStatus": d[review_col].map(clean) if review_col else "",
        "NumberSubmitters": d[submit_col].map(clean) if submit_col else "",
        "Origen": d[origin_col].map(clean) if origin_col else "",
    })
    x = x[x["VariationID"] != ""].drop_duplicates(["Gen", "VariationID"])
    frames.append(x)

master = pd.concat(frames, ignore_index=True)

# 2) Incorporar fenotipos depurados (una variante puede tener varios)
if PHENOTYPES.exists():
    p = read_tsv(PHENOTYPES, "fenotipos")
    p_gene = choose(p, ["Gen", "Gene"], True)
    p_id = choose(p, ["VariationID"], True)
    p_name = choose(p, ["Fenotipo", "Phenotype"], True)
    p = p.copy()
    p[p_name] = p[p_name].fillna("").astype(str).str.strip()
    excluded = {"", "not provided", "not specified", "unknown", "not applicable", "nan", "none"}
    p = p[~p[p_name].str.lower().isin(excluded)]
    agg = (p.groupby([p_gene, p_id])[p_name]
           .apply(lambda s: " | ".join(sorted(set(v for v in s if v))))
           .reset_index(name="Fenotipos_ClinVar"))
    agg = agg.rename(columns={p_gene:"Gen", p_id:"VariationID"})
    master = master.merge(agg, on=["Gen","VariationID"], how="left")
else:
    master["Fenotipos_ClinVar"] = ""

# 3) Incorporar regiones funcionales
if REGIONS.exists():
    r = read_tsv(REGIONS, "regiones")
    keep = [c for c in ["Gene","VariationID","Protein_position","Functional_region","Overlapping_domains"] if c in r.columns]
    r = r[keep].drop_duplicates(["Gene","VariationID"])
    r = r.rename(columns={"Gene":"Gen","Protein_position":"Protein_position_region"})
    master = master.merge(r, on=["Gen","VariationID"], how="left")
else:
    master["Protein_position_region"] = ""
    master["Functional_region"] = ""
    master["Overlapping_domains"] = ""

# 4) Incorporar conservación
if CONSERVATION.exists():
    c = read_tsv(CONSERVATION, "conservación")
    c_gene = choose(c, ["Gene","Gen"], True)
    c_id = choose(c, ["VariationID"], True)
    keep = [col for col in ["Identidad_pct","Cobertura_pct","Conservacion_completa","Clasificacion_conservacion"] if col in c.columns]
    c = c[[c_gene,c_id] + keep].drop_duplicates([c_gene,c_id])
    c = c.rename(columns={c_gene:"Gen", c_id:"VariationID"})
    master = master.merge(c, on=["Gen","VariationID"], how="left")
else:
    for col in ["Identidad_pct","Cobertura_pct","Conservacion_completa","Clasificacion_conservacion"]:
        master[col] = ""

# 5) Extraer posición y cambio aminoacídico desde HGVS p.
parsed = master["HGVS"].apply(parse_protein)
master[["Posicion_parseada","Aminoacido_normal","Aminoacido_alterado","Tipo_cambio_proteico"]] = pd.DataFrame(parsed.tolist(), index=master.index)
region_pos = master["Protein_position_region"].fillna("").astype(str).str.strip()
region_pos = region_pos.mask(region_pos.str.lower().isin(["nan", "none", "<na>"]), "")
parsed_pos = master["Posicion_parseada"].fillna("").astype(str).str.strip()
master["Posicion_proteica"] = region_pos.where(region_pos.ne(""), parsed_pos)
master["Posicion_proteica"] = master["Posicion_proteica"].astype(str).str.replace(r"\.0$", "", regex=True)

# 6) Verificar aminoácido de referencia frente al FASTA UniProt local
seq_cache = {}
checks = []
for _, row in master.iterrows():
    gene, pos, aa_ref = row["Gen"], row["Posicion_proteica"], row["Aminoacido_normal"]
    if not gene or not pos or not aa_ref or not str(pos).isdigit():
        checks.append("No verificable")
        continue
    if gene not in seq_cache:
        seq_cache[gene] = read_reference(gene)
    seq = seq_cache[gene]
    if not seq or int(pos) < 1 or int(pos) > len(seq):
        checks.append("Fuera de rango/no FASTA")
    else:
        checks.append("Coincide" if seq[int(pos)-1] == aa_ref else f"No coincide (FASTA={seq[int(pos)-1]})")
master["Verificacion_aminoacido_referencia"] = checks

# 7) Condición asociada: usar fenotipos depurados; no inferir causalidad
master["Condicion_asociada_registrada"] = master["Fenotipos_ClinVar"].fillna("")

# Ordenar columnas
preferred = [
    "Categoria","Gen","VariationID","HGVS","Clasificacion_clinica","Tipo_variante_ADN",
    "Posicion_proteica","Aminoacido_normal","Aminoacido_alterado","Tipo_cambio_proteico",
    "Functional_region","Overlapping_domains","Identidad_pct","Cobertura_pct",
    "Conservacion_completa","Clasificacion_conservacion","Condicion_asociada_registrada",
    "ReviewStatus","NumberSubmitters","RCVaccession_original","Origen",
    "Verificacion_aminoacido_referencia"
]
master = master[[c for c in preferred if c in master.columns]]
master.to_csv(OUT/"tabla_maestra_variantes.tsv", sep="\t", index=False)

# 8) Controles positivos y negativos: variantes con posición y cambio proteico explícito.
# VUS no se usan como control. Frameshift/stop se mantienen etiquetados para que FPCB
# decida si soporta truncamientos; no deben confundirse con sustituciones missense simples.
controls = master[
    master["Categoria"].isin(["Patogenicas","Benignas"]) &
    master["Posicion_proteica"].astype(str).str.match(r"^\d+$") &
    master["Aminoacido_normal"].astype(str).str.len().gt(0) &
    master["Aminoacido_alterado"].astype(str).str.len().gt(0)
].copy()

controls["Tipo_control"] = controls["Categoria"].map({
    "Patogenicas":"Positivo",
    "Benignas":"Negativo"
})
controls = controls.rename(columns={
    "Posicion_proteica":"Posicion",
    "Functional_region":"Dominio_o_region",
    "Clasificacion_conservacion":"Conservacion",
    "Condicion_asociada_registrada":"Condicion_asociada"
})
control_cols = [
    "Tipo_control","Gen","Posicion","Aminoacido_normal","Aminoacido_alterado",
    "Tipo_cambio_proteico","Conservacion","Dominio_o_region","Condicion_asociada",
    "VariationID","HGVS","Clasificacion_clinica","ReviewStatus","NumberSubmitters",
    "Verificacion_aminoacido_referencia"
]
controls[[c for c in control_cols if c in controls.columns]].to_csv(
    OUT/"base_controles_FPCB.tsv", sep="\t", index=False
)

# Variantes sin posición proteica directa o sin cambio de aminoácido interpretables
not_direct = master[
    master["Posicion_proteica"].astype(str).str.strip().eq("") |
    master["Aminoacido_normal"].astype(str).str.strip().eq("") |
    master["Aminoacido_alterado"].astype(str).str.strip().eq("")
].copy()
not_direct.to_csv(OUT/"variantes_sin_cambio_proteico_directo.tsv", sep="\t", index=False)

summary = (master.groupby(["Categoria","Gen"]).size()
           .reset_index(name="Numero_registros"))
summary.to_csv(OUT/"resumen_entrega.tsv", sep="\t", index=False)

print("\nCONSOLIDACIÓN TERMINADA")
print("Total de registros:", len(master))
print("\nRegistros por categoría y gen:")
print(summary.to_string(index=False))
print("\nControles positivos/negativos con cambio proteico explícito:", len(controls))
print("Variantes sin cambio proteico directo:", len(not_direct))
print("Revisar la columna Verificacion_aminoacido_referencia antes de entregar.")
print("\nArchivos creados en:", OUT)
