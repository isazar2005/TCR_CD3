# Variantes del complejo TCR-CD3

Herramienta para identificar y caracterizar variantes en los genes **CD3D, CD3E, CD3G y CD247** (subunidades CD3δ, CD3ε, CD3γ y CD3ζ del complejo TCR-CD3) y relacionarlas con patologías inmunológicas reportadas.

Proyecto de la materia *Fundamentos de Programación para Ciencias Biológicas*.
Autores: Santiago Matta Muñoz (Programación), María José Oquendo Chavarría (Bioinformática).

> Herramienta con fines informativos y de apoyo al análisis bioinformático. No sustituye una evaluación ni un diagnóstico clínico.

## Flujo general

```
Lecturas Nanopore (FASTQ)
  → control de calidad → mapeo a GRCh38 completo → extracción de los 4 genes
  → llamado de variantes → VCF normalizado                  ← Bioinformática (en curso)
VCF → anotación: proteína, región, ITAM, conservación, ClinVar
  → prioridad → reporte                                     ← Programación (funciona)
```

El punto de unión entre las dos partes es un **VCF en GRCh38**, normalizado con
`bcftools norm -m -any -f GRCh38.fa`. Mientras llega el VCF real, la herramienta
se prueba con un paciente simulado (`datos/ejemplos/paciente_prueba.vcf`).

## Qué hace hoy

| Paso | Script | Qué hace |
|---|---|---|
| Variantes conocidas | `analisis/variantes_conocidas.py` | Filtra ClinVar (4 genes, GRCh38) y clasifica cada variante: consecuencia (missense, nonsense, *splicing*… ubicando la variante con los exones MANE que entregó Bioinformática), región de la proteína, **núcleo del ITAM** (la Y y la L/I en Y+3 de cada YxxL/I), qué tan distinto es el aminoácido nuevo (BLOSUM62 y Grantham) y conservación. Verifica la numeración contra UniProt y AlphaFold |
| Conservación | `analisis/conservacion.py` | Descarga ortólogos de 6 especies (ratón, rata, vaca, pollo, *Xenopus tropicalis*, fugu), los alinea con MAFFT y calcula, posición por posición, cuántas especies tienen el mismo aminoácido que el humano |
| Reporte | `analisis/reporte.py` | Lee un VCF: control de calidad (FILTER, QUAL ≥ 20, DP ≥ 10), cigosidad por alelo, cruce con ClinVar y **prioridad** (Alta, Media, Baja, No evaluable), que considera la región, el núcleo del ITAM y la conservación. Agrega la enfermedad de cada gen y una **interpretación por herencia** (recesiva: portador, posible heterocigoto compuesto o compatible con la enfermedad; con genotipos en fase de lecturas largas decide si dos variantes están en la misma copia o en copias distintas). Genera un `.csv` y un `.md` con una ficha por variante |
| Random Forest | `analisis/modelo_patogenicidad.py` | Modelo de patogenicidad entrenado con 187 856 missense de todo ClinVar (sin los genes CD3), con el cambio de aminoácido y la región de la proteína en UniProt. Da la probabilidad de que una missense sea patogénica (columna `prob_rf`). ROC-AUC 0.79 validado por gen, contra 0.67 de Grantham solo |
| ACMG bayesiano | `analisis/bayes_acmg.py` | Combina la evidencia de cada variante (pérdida de función, graduada según si el ARN se degrada por NMD, núcleo del ITAM, Random Forest calibrado, frecuencia) con el marco bayesiano de ACMG (Tavtigian 2018) en una probabilidad de ser patogénica y una clase. No usa ClinVar: comparado a ciegas con sus 930 variantes, ninguna benigna sale patogénica ni ninguna patogénica sale benigna |
| Poblaciones | `analisis/poblaciones.py` | Frecuencias de gnomAD v4 de los 4 genes y, con las patogénicas de ClinVar, cuántas personas son **portadoras** (≈ 2q) y cuántas estarían **afectadas** (≈ q²) en cada población. Con la población de origen del paciente, el reporte calcula el riesgo de que su pareja sea portadora y de tener un hijo afectado |
| REF local | `analisis/referencia.py` | Comprueba que la REF del VCF sea la de GRCh38 con la secuencia de las 2 regiones guardada en el repositorio: no envía datos del paciente a ningún lado |
| Reporte del mapeo | `analisis/cobertura.py` | Lee la cobertura por exón de mosdepth y dice, gen por gen, si se pudo evaluar. Un gen sin variantes pero con exones sin lecturas sale como "no se puede descartar", no como normal |
| VEP | `analisis/vep.py` | Con `--vep`, anota las variantes que **no** están en ClinVar con la API de Ensembl (cambio en la proteína, SIFT, PolyPhen, frecuencia en gnomAD) y comprueba que la REF del VCF sea la de GRCh38. Envía las coordenadas a Ensembl: solo con datos simulados o públicos |
| Interfaz | `interfaz/app.py` | **App principal**: una sola página con 5 pestañas (reporte, variantes, regiones, estructura, poblaciones) |
| | `interfaz/ver_reporte.py` | Subir un VCF y ver el reporte: resumen, fichas por prioridad y descarga |
| | `interfaz/ver_variantes.py` | Variantes de ClinVar sobre cada proteína, con filtros y visor 3D |
| | `interfaz/ver_proteinas.py` | Regiones funcionales en barras |
| | `interfaz/ver_estructura.py` | Modelo de AlphaFold coloreado por confianza o por región |
| | `interfaz/ver_poblaciones.py` | Portadores por gen y población (gnomAD) |
| Pruebas | `pruebas/` | 298 pruebas automáticas con pytest (también de la interfaz), incluida una validación ciega de la prioridad con las patogénicas y benignas de ClinVar |

## Resultados principales (ClinVar, noviembre de 2026)

- **930 variantes** en los 4 genes: 68 patogénicas, 500 benignas, 310 de significado incierto (VUS), 31 en conflicto y 21 sin clasificar.
- De las 68 patogénicas, **solo 3 son missense**; casi todas destruyen la proteína (nonsense, *frameshift*, *splicing*).
- **236 VUS missense**: interpretarlas es el aporte principal de la herramienta. 65 están en un ITAM, pero solo **11 tienen un aminoácido idéntico en las 6 especies**, entre ellas las 3 que cambian el núcleo del motivo: CD3D p.Leu152Pro, CD3G p.Leu174Pro y CD3E p.Tyr188Cys.
- Comparar solo con ratón y rata dice poco (57 de esas 65 VUS están conservadas en ambos); las especies lejanas son las que separan.
- **Regla de conservación:** una posición es *conservada* si todas las especies comparables tienen el aminoácido humano y hay al menos 5 de 6 comparables. Cumplen 28 de 236 VUS, 1 de 10 benignas y ninguna de las 3 patogénicas. Una missense conservada en ITAM, transmembrana o Ig-like sube a prioridad **Alta** (19 VUS, además de las 3 del núcleo del ITAM). La conservación nunca baja la prioridad: las 3 missense patogénicas conocidas (CD247 p.Gln70) están en una posición variable.

## Estructura

| Carpeta | Contenido |
|---|---|
| `analisis/` | Scripts de análisis (ver la tabla de arriba) |
| `interfaz/` | Secciones de Streamlit (una función `mostrar()` cada una); `app.py` las junta en pestañas y `comun.py` guarda colores y nombres compartidos |
| `pruebas/` | Pruebas automáticas (pytest) |
| `datos/regiones_funcionales/` | `regiones.csv`, curado a mano desde UniProt |
| `datos/ortologos/` | `ortologos.csv` (accesiones elegidas a mano y su justificación) y lo que genera `conservacion.py`: secuencias, alineamientos, conservación por posición y registros de versión |
| `datos/enfermedades/` | Enfermedad de cada gen con OMIM, herencia y validez de ClinGen (curada por Bioinformática) |
| `datos/referencias/` | Secuencias de proteína canónicas de UniProt (FASTA) |
| `datos/estructuras/` | Modelos de AlphaFold (`.pdb`) |
| `datos/ejemplos/` | Variantes conocidas (`.csv`, `.vcf`) y el paciente simulado |
| `datos/clinvar/` | `variant_summary.txt.gz` (no se sube; ver "Datos") |
| `Proyecto_Bioinfo/` | Trabajo de Bioinformática (bitácoras y análisis de VUS), todavía sin integrar |
| `documentos/` | Bitácora y anteproyecto |
| `resultados/` | Archivos generados por el código (no se suben) |

Convenciones:
- Isoforma canónica de UniProt y numeración desde la metionina 1 (como ClinVar).
- Coordenadas genómicas en GRCh38; genes con su símbolo HGNC (`CD247`, no `CD3Z`).
- Los datos descargados no se editan a mano: lo derivado se genera con código.

## Instalación

```bash
conda env create -f environment.yml
conda activate tcrcd3
```

## Datos

ClinVar (no se incluye en el repositorio por su tamaño, 437 MB):

```bash
curl -o datos/clinvar/variant_summary.txt.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
```

## Uso

Desde la carpeta principal del proyecto:

```bash
# 1. Análisis
python analisis/conservacion.py alinear       # conservación (los ortólogos ya están descargados)
python analisis/modelo_patogenicidad.py descargar   # proteoma de UniProt (una vez)
python analisis/modelo_patogenicidad.py entrenar    # Random Forest (~1–2 min; solo si cambia ClinVar)
python analisis/poblaciones.py descargar      # frecuencias de gnomAD (una vez)
python analisis/variantes_conocidas.py        # → datos/ejemplos/variantes_conocidas.csv
python analisis/poblaciones.py riesgo         # portadores por gen y población
python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf   # → resultados/reporte_paciente_prueba.md
python analisis/reporte.py datos/ejemplos/paciente_variantes_nuevas.vcf --vep   # variantes que no están en ClinVar
python analisis/reporte.py datos/ejemplos/paciente_fase.vcf   # genotipos en fase (lecturas largas): cis / trans
python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf --poblacion=amr   # con riesgo familiar
python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf --cobertura=datos/ejemplos/paciente_prueba.regions.bed   # con reporte del mapeo

# 2. Interfaz (se abre en el navegador, http://localhost:8501)
streamlit run interfaz/app.py

# 3. Pruebas
pytest pruebas/
```

`python analisis/conservacion.py descargar` vuelve a bajar los ortólogos de UniProt; solo hace falta si cambia `ortologos.csv`.

## Pendiente

- **Bioinformática:** pipeline de Nanopore (NanoPlot/chopper → minimap2 → Clair3 o bcftools), cobertura con mosdepth (el reporte ya la lee), justificación de los filtros de calidad y de cobertura para Nanopore.
- **Programación:**
  - VEP local (sin enviar datos afuera) para pacientes reales.
- **Capa de riesgo:** pLDDT de AlphaFold y conservación en el Random Forest; confirmar con el profesor el alcance de lo demográfico.

## Referencias

- Landrum M. J. et al. (2018). ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Res* 46(D1):D1062-D1067.
- The UniProt Consortium (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Res* 51(D1):D523-D531.
- Jumper J. et al. (2021). Highly accurate protein structure prediction with AlphaFold. *Nature* 596:583-589.
- Katoh K., Standley D. M. (2013). MAFFT multiple sequence alignment software version 7. *Mol Biol Evol* 30(4):772-780.
- Richards S. et al. (2015). Standards and guidelines for the interpretation of sequence variants. *Genet Med* 17(5):405-24.
- Chen S. et al. (2024). A genomic mutational constraint map using variation in 76,156 human genomes. *Nature* 625:92-100 (gnomAD).
- Tavtigian S. V. et al. (2018). Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. *Genet Med* 20(9):1054-1060.
- de Saint Basile G. et al. (2004). Severe combined immunodeficiency caused by deficiency in either the delta or the epsilon subunit of CD3. *J Clin Invest* 114(10):1512-7.
