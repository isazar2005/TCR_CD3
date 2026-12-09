import pysam

vcf_in = "resultados/CD3_ONT_filtrado.vcf.gz"
vcf_out = "resultados/CD3_ONT_GRCh38.vcf.gz"

offsets = {
    "NC_000001.11:167425026-167518640": ("chr1", 167425026),
    "NC_000011.10:118304700-118355161": ("chr11", 118304700),
}

vcf = pysam.VariantFile(vcf_in)

header = vcf.header.copy()

header.contigs.add("chr1", length=248956422)
header.contigs.add("chr11", length=135086622)

out = pysam.VariantFile(vcf_out, "wz", header=header)

for record in vcf:

    chrom = record.contig

    if chrom not in offsets:
        continue

    new_chrom, start = offsets[chrom]

    # Conversión de posición relativa a coordenada GRCh38.
    # VCF utiliza coordenadas 1-based.
    new_pos = start + record.pos - 1

    # Crear un registro nuevo con el cromosoma y posición correctos.
    new_record = out.new_record(
        contig=new_chrom,
        start=new_pos - 1,
        id=record.id,
        alleles=record.alleles,
        qual=record.qual
    )

    # Copiar filtros.
    for filt in record.filter.keys():
        new_record.filter.add(filt)

    # Copiar información INFO.
    for key, value in record.info.items():
        new_record.info[key] = value

    # Copiar información FORMAT de las muestras.
    for sample in record.samples:
        for key, value in record.samples[sample].items():
            new_record.samples[sample][key] = value

    out.write(new_record)

out.close()
vcf.close()

print(f"VCF convertido: {vcf_out}")

