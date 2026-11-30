# CLAUDE.md: Proyecto TCR-CD3

Contexto para Claude Code. Léelo completo al empezar cada sesión.

## Qué es el proyecto

Herramienta en Python para **identificar y caracterizar variantes en CD3D, CD3E, CD3G y CD247** (las subunidades CD3δ, CD3ε, CD3γ y CD3ζ del complejo TCR-CD3) y relacionarlas con patologías inmunológicas reportadas. Es el proyecto de la materia *Fundamentos de Programación para Ciencias Biológicas*.

- **Equipo:** Santiago Matta Muñoz (Programación, dueño del repositorio) y María José Oquendo Chavarría (Bioinformática). Hay al menos otra compañera que hizo el análisis de VUS (ver "Trabajo de las compañeras").
- **Repositorio:** https://github.com/santma19-gif/TCR_CD3 (público, licencia MIT). Por ahora solo trabaja Santiago, directo en `main`.
- **Aviso obligatorio en todo reporte:** la herramienta es informativa y de apoyo al análisis bioinformático; no sustituye una evaluación ni un diagnóstico clínico.

## La dirección actual (sugerencia del profesor, noviembre de 2026)

La herramienta debe partir de **datos crudos de secuenciación (Oxford Nanopore)**, como en un hospital, y no de un FASTA ya armado:

```
FASTQ (Nanopore) → control de calidad → mapeo a GRCh38 completo → extraer los 4 genes
  → llamado de variantes → VCF            ← Bioinformática
VCF → anotación (proteína, región, ITAM, ClinVar) → prioridad → reporte   ← Programación (ya funciona)
  → (opcional) capa de riesgo: Random Forest y/o modelo bayesiano
```

Lo que más le interesa al profesor: la **estandarización del análisis** (qué filtros se usan y por qué) y un **reporte del mapeo**. Advirtió que la calidad de Nanopore puede ser baja para detectar polimorfismos.

**El "contrato" entre las dos partes es un VCF en GRCh38.** Programación trabaja con VCF de prueba hasta que Bioinformática entregue el real. Lo que Bioinformática debe entregar: el VCF de los 4 genes, la cobertura por gen (para decir "no evaluable" si es baja), un BED con las coordenadas de genes y exones, y los transcritos MANE Select.

## Cómo correr todo

Desde la carpeta principal del proyecto, con el ambiente `tcrcd3`:

```bash
conda activate tcrcd3

# ClinVar (437 MB, no está en git; solo hace falta una vez)
curl -o datos/clinvar/variant_summary.txt.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz

python analisis/variantes_conocidas.py                          # → datos/ejemplos/variantes_conocidas.csv y .vcf
python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf   # → resultados/reporte_paciente_prueba.csv y .md

streamlit run interfaz/ver_variantes.py    # variantes de ClinVar sobre las proteínas + visor 3D
streamlit run interfaz/ver_proteinas.py    # regiones en barras
streamlit run interfaz/ver_estructura.py   # modelo de AlphaFold coloreado
```

## Estructura

| Ruta | Qué es |
|---|---|
| `analisis/variantes_conocidas.py` | Filtra ClinVar (4 genes, GRCh38), clasifica, anota región y núcleo del ITAM, verifica la numeración contra FASTA/AlphaFold. Genera el CSV y el VCF de prueba |
| `analisis/reporte.py` | **VCF → reporte.** Control de calidad (FILTER, QUAL ≥ 20, DP ≥ 10), cigosidad, cruce con variantes conocidas, prioridad por reglas. Genera `.csv` y `.md` en `resultados/`. Tiene `generar_reporte(ruta)` para usarlo desde la interfaz |
| `interfaz/ver_variantes.py` | Chupetines por grupo clínico, filtros con casillas, ★ en el núcleo del ITAM, visor 3D por variante (truncante o puntual) |
| `interfaz/ver_proteinas.py` | Barras de regiones de `regiones.csv` |
| `interfaz/ver_estructura.py` | Modelo de AlphaFold por pLDDT o por regiones; resalta tirosinas canónicas del ITAM |
| `interfaz/app.py` | **Desactualizado:** primera prueba con datos inventados. Pendiente: convertirlo en la app principal con menú |
| `datos/regiones_funcionales/regiones.csv` | Regiones de las 4 proteínas, **curado a mano desde UniProt**. Es la única carpeta de `datos/` que se edita a mano |
| `datos/referencias/` | FASTA canónicos de UniProt. **Faltan CD3G y CD247** (el código usa la secuencia de AlphaFold mientras tanto) |
| `datos/estructuras/` | Modelos de AlphaFold `AF-<UniProt>-F1-model_v6.pdb` de las 4 proteínas |
| `datos/ejemplos/` | Generados: `variantes_conocidas.csv/.vcf`; y `paciente_prueba.vcf` (paciente simulado, 9 variantes) |
| `datos/clinvar/` | `variant_summary.txt.gz` (ignorado por git). `clinvar_CD3E.tsv` es una exportación vieja que ya no usa nadie |
| `resultados/` | Salidas generadas (ignorado por git) |
| `documentos/Bitacora.md` | Bitácora de octubre (la bitácora completa está en el proyecto de Claude.ai) |

## Convenciones (no romperlas)

- **Isoforma canónica de UniProt** siempre. **Numeración desde Met1** (precursor), como ClinVar/HGVS. Algunos artículos cuentan desde la proteína madura: CD3γ S148 aparece como S126.
- **Coordenadas genómicas en GRCh38.** En los VCF, cromosomas con prefijo `chr`.
- Columna `gen`: **símbolo HGNC** (`CD247`, no `CD3Z`).
- En `regiones.csv`: los motivos son `motif` (minúscula); la descripción del ITAM es exactamente `ITAM`, sin número; la transmembrana tiene descripción `helice`; las filas van ordenadas por posición.
- Transcritos de ClinVar: `NM_000732.6` (CD3D), `NM_000733.4` (CD3E), `NM_000073.3` (CD3G), `NM_198053.3` (CD247). Falta confirmar que sean MANE Select.
- Los datos descargados no se editan a mano; lo derivado se genera con código.
- Código y comentarios **en español**, con nombres descriptivos (`posicion_proteina`, no `pp`). El estilo es didáctico: es un curso, el código tiene que poder explicarse.
- No subir a git archivos pesados (`*.gz`, `*.fastq`, `*.bam`, `*.cram`) ni claves (`.env`). Límite de GitHub: 100 MB por archivo.

## Biología y decisiones clave

- **ITAM:** patrón `YxxL/I – (6–8 aa) – YxxL/I`. Hay 10 ITAM en el complejo: uno en CD3ε (×2), CD3δ y CD3γ, y tres en cada CD3ζ (×2).
- **Núcleo del ITAM** (columna `nucleo_ITAM`): la tirosina (Y) y la L/I en **Y+3** de cada `YxxL/I`, etiquetadas `Y1`, `L1`, `Y2`, `L2`. La Y se fosforila y la L/I ayuda a que ZAP-70 reconozca el ITAM. Otras tirosinas dentro del rango del ITAM (como la Y64 de CD3ζ) **no** cuentan. Las sinónimas no se marcan.

  | Proteína | Núcleo |
  |---|---|
  | CD3ε | Y188, I191, Y199, L202 |
  | CD3δ | Y149, L152, Y160, L163 |
  | CD3γ | Y160, L163, Y171, L174 |
  | CD3ζ | Y72/L75, Y83/L86, Y111/L114, Y123/I126, Y142/L145, Y153/L156 |

- **Validación de numeración:** ClinVar, UniProt, `regiones.csv` y AlphaFold coinciden en los 4 genes (293 `ok` y 0 desajustes contra FASTA; todas las variantes coinciden con AlphaFold).
- **AlphaFold** (monómero por proteína): sirve para Ig-like y transmembrana. La cola citoplasmática (donde están los ITAM) tiene pLDDT bajo y es desordenada: ahí se interpreta con la región, no con la forma 3D.
- **Genoma (WGS) y no transcriptoma:** los genes CD3 solo se expresan en linfocitos T. Mapear contra **GRCh38 completo** y después extraer la región; mapear solo contra los 4 genes genera variantes falsas. CD3D, CD3E y CD3G están juntos en 11q23.3; CD247 en 1q24.2.
- **Machine learning:** con los 4 genes no hay datos (3 missense patogénicas y 10 benignas). Plan: Random Forest **entrenado con las missense de todo ClinVar** (patogénica/probablemente patogénica contra benigna/probablemente benigna), con características del cambio de aminoácido (BLOSUM62, Grantham, tamaño, hidrofobicidad, carga, Pro/Gly/Cys, posición relativa), validado con `GroupKFold` por gen y ROC-AUC, y aplicado a las VUS de CD3. Para lo demográfico (sugerencia del profesor): modelo **bayesiano** con datos públicos agregados (prevalencia por población como previa, *odds ratios* de SNP de riesgo del GWAS Catalog y frecuencias de gnomAD). Ojo: las patogénicas de ClinVar en CD3D/E/G causan inmunodeficiencias monogénicas raras (tipo SCID); el riesgo poblacional aplica a SNP comunes (CD247 tiene asociaciones con autoinmunidad), que son otro tipo de variante.

## Resultados actuales (ClinVar, noviembre de 2026)

927 variantes en los 4 genes (GRCh38): 68 patogénicas, 500 benignas, 307 VUS, 31 en conflicto y 21 sin clasificar.

- Patogénicas: 22 nonsense, 19 *splicing*, 17 frameshift, 4 pérdida del inicio, **solo 3 missense**.
- **231 missense VUS** (+3 de pérdida del inicio = 234): el aporte principal de la herramienta es ayudar a interpretarlas.
- 6 variantes descritas solo en coordenadas genómicas (`solo_genomica`), una patogénica en CD3G (`NC_000011.10:g.118349744_118349760del`).
- En el núcleo del ITAM: CD3E p.Tyr188Cys (Y1, VUS), CD3D p.Leu152Pro (L1, VUS), CD3G p.Leu174Pro (L2, VUS), CD3G p.Tyr171His (Y2, conflicto), CD3G p.Tyr171Ter (Y2, patogénica), CD3D p.Leu152fs (L1, VUS).

## Trabajo de las compañeras (resúmenes; los originales no están en el repositorio)

**"Inicio de Proyecto 7 Nov" (Bioinformática, María José).** Ambiente `bioinfo` (Python 3.11, pandas, Biopython, requests, BLAST); estructura `data/`, `src/`, `results/`; descarga por API de UniProt (FASTA y JSON) de los 4 genes; conteo de ClinVar con `awk` (927, igual que aquí). Pendiente suyo: OMIM (requiere clave de API; mientras tanto `PhenotypeList` de ClinVar trae la enfermedad).

**Informe de análisis de VUS.** De 307 VUS → 234 missense → conservación con ortólogos y MAFFT (3 especies: 145 conservadas 3/3, 35 en 2/3, 54 no) → 65 en ITAM → **50 conservadas 3/3 y en ITAM** → análisis fisicoquímico → 3 en el núcleo del motivo: CD3D p.Leu152Pro, CD3G p.Leu174Pro, CD3E p.Tyr188Cys. **Los conteos coinciden con `variantes_conocidas.csv`.** Problemas: no hay scripts ni comandos registrados (especies, accesiones, versión y parámetros de MAFFT, regla de "conservado"); 3 especies es poco informativo; dice "residuo inmediatamente después de Y" cuando la L/I está en Y+3; está redactado en tercera persona.

Cuando lleguen sus documentos o scripts, van en `documentos/` (por ejemplo `documentos/bioinformatica/`) y se deben integrar al repositorio.

### Carpeta `Proyecto_Bioinfo/` (agregada el 30 de noviembre; trabajo de las compañeras)

Copiada tal cual; **todavía no está integrada** al resto del repositorio (tiene su propia estructura y nombres).

| Ruta | Contenido |
|---|---|
| `Proyecto_Bioinfo/Bitácoras/` | `Inicio_de _Proyecto_7_Nov.docx` y `Informe_analisis_VUS_TCR_CD3.docx`: los dos documentos resumidos arriba. Son `.docx`: para leerlos usar `pandoc archivo.docx -t markdown` o python-docx |
| `Proyecto_Bioinfo/Carpetas_Datos_Generados/Proyecto_Bioinfo/` | Proyecto de María José (Bioinformática): `data/reference/` (UniProt) y `data/clinvar/` |
| `Proyecto_Bioinfo/Carpetas_Datos_Generados/proyecto_TCR_CD3/` | Análisis de VUS (ver abajo) |
| `.../proyecto_TCR_CD3/scripts/` | `analizar_conservacion.py` (hay también un `.py.save`, copia de respaldo del editor), `anotar_regiones.py`, `analizar_cruce.py`, `analizar_cambios_aa.py`, `mapear_posicion_ITAM.py`, `analizar_motivo_ITAM.py` |
| `.../proyecto_TCR_CD3/datos/` | Tablas intermedias de ClinVar en `.txt`, varias aparentemente duplicadas (`todas_variantes.txt` y `todas_variantes_CD3.txt`, `variantes_GRCh38.txt` y `variantes_GRCh38_CD3.txt`, del mismo tamaño) |
| `.../proyecto_TCR_CD3/resultados/secuencias/` | FASTA humanos de los 4 genes (**incluye CD3G y CD247**, que faltan en `datos/referencias/`) y ortólogos de **ratón y rata** |
| `.../proyecto_TCR_CD3/resultados/alineamientos/` | Alineamientos MAFFT humano/ratón/rata por gen |
| `.../proyecto_TCR_CD3/resultados/` | Conservación de las VUS missense, anotación por regiones y las 50 VUS conservadas en ITAM con su mapeo en el motivo |

Hay **dos copias más de ClinVar** (`.../datos_crudos/variant_summary.txt.gz.1` y `.../data/clinvar/variant_summary.txt.gz`, 437 MB cada una), ignoradas por git. Es la misma descarga que `datos/clinvar/`; sobran.

Para la auditoría: revisar si los scripts corren, de qué archivos dependen (rutas), cómo definen "conservado", si usan las mismas regiones que `regiones.csv`, y qué parte se puede integrar a `analisis/` como paso reproducible. Las 3 especies son humano, ratón y rata: muy cercanas, por eso "conservado 3/3" es poco informativo; conviene agregar especies más lejanas (ave, anfibio, pez).

## Pendientes

**Programación**
- [ ] Auditoría inicial del repositorio (primera tarea en Claude Code).
- [ ] Reporte en Streamlit: subir un VCF y ver las fichas (usar `generar_reporte` de `analisis/reporte.py`).
- [ ] App única con menú (`interfaz/app.py`) que junte las páginas.
- [ ] Juntar `COLORES`, `CARRILES` y `nombre_region` (repetidos en 3 scripts) en un módulo compartido.
- [ ] Anotar variantes que no están en ClinVar (coordenada genómica → cambio de proteína; VEP de Ensembl o código propio con el transcrito).
- [ ] Rango de genes en `reporte.py`: hoy se aproxima con las posiciones de ClinVar; reemplazar por el BED de Bioinformática.
- [ ] Capa de riesgo: Random Forest de patogenicidad y/o modelo bayesiano.
- [ ] Integrar los scripts de `Proyecto_Bioinfo/.../proyecto_TCR_CD3/scripts/` (conservación con MAFFT) a `analisis/` y agregar una columna `conservacion`; regla de prioridad "ITAM + conservada".
- [ ] Borrar `datos/clinvar/clinvar_CD3E.tsv` (ya no se usa).

**Datos**
- [ ] FASTA de CD3G y CD247 en `datos/referencias/` (ya existen en `Proyecto_Bioinfo/.../proyecto_TCR_CD3/resultados/secuencias/`; verificar que sean la canónica de UniProt y copiarlos).
- [ ] Confirmar transcritos MANE Select en NCBI.
- [ ] `sitios_importantes.csv` (puentes disulfuro, glicosilaciones, fosfositios curados en UniProt).
- [ ] Confirmar qué son los *Modified residue* de CD247 en UniProt.

**Bioinformática**
- [ ] Datos públicos de Nanopore de humano (genoma). Candidato para validar: HG002 de Genome in a Bottle.
- [ ] Pipeline: NanoPlot/chopper → minimap2 → samtools (BED) → Clair3 o bcftools → VCF; reporte de cobertura.
- [ ] Documentar los filtros del llamado de variantes.
- [ ] Unificar los ambientes `tcrcd3` y `bioinfo` en `environment.yml`.

**Por definir**
- [ ] Confirmar con el profesor que el repositorio puede ser público.

## Cómo trabajar en este repositorio

- Antes de cambiar algo grande, explica el plan. Muestra los cambios antes de aplicarlos.
- Después de cambiar un script, **córrelo** y verifica el resultado con los datos reales.
- Commits pequeños, con mensaje en español que diga qué cambió. Haz commit solo cuando Santiago lo pida.
- Al terminar cada sesión, actualiza la sección **Pendientes** de este archivo.
