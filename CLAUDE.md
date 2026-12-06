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

**El "contrato" entre las dos partes es un VCF en GRCh38.** Programación trabaja con VCF de prueba hasta que Bioinformática entregue el real. Lo que Bioinformática debe entregar: el VCF de los 4 genes, la cobertura por gen (para decir "no evaluable" si es baja), un BED con las coordenadas de genes y exones, y los transcritos MANE Select. **Ya entregados (6 de diciembre):** los exones MANE en TSV y BED (ver `Proyecto_Bioinfo/`); faltan el VCF y la cobertura.

## Cómo correr todo

Desde la carpeta principal del proyecto, con el ambiente `tcrcd3`:

```bash
conda activate tcrcd3

# ClinVar (437 MB, no está en git; solo hace falta una vez)
curl -o datos/clinvar/variant_summary.txt.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz

python analisis/conservacion.py descargar   # ortólogos de UniProt (necesita internet; solo si cambia ortologos.csv)
python analisis/conservacion.py alinear     # MAFFT → datos/ortologos/conservacion_por_posicion.csv
python analisis/modelo_patogenicidad.py descargar   # proteoma humano de UniProt (9 MB, no está en git; solo una vez)
python analisis/modelo_patogenicidad.py entrenar    # Random Forest con todo ClinVar (~1–2 min) → datos/modelo/; solo si cambia ClinVar, UniProt o el modelo
python analisis/referencia.py descargar    # secuencia de GRCh38 de las 2 regiones (Ensembl; solo coordenadas fijas, ~160 kb) → datos/referencias/; solo una vez
python analisis/referencia.py comprobar    # las 930 REF de ClinVar deben coincidir con la secuencia guardada
python analisis/cobertura.py simular       # cobertura simulada de paciente_prueba (formato de mosdepth) → datos/ejemplos/
python analisis/poblaciones.py descargar   # frecuencias de gnomAD v4 de los 4 genes (API; solo envía los nombres de los genes) → datos/gnomad/gnomad_cd3.csv
python analisis/variantes_conocidas.py                          # → datos/ejemplos/variantes_conocidas.csv y .vcf
python analisis/poblaciones.py riesgo      # portadores y afectados por gen y población → datos/gnomad/riesgo_por_poblacion.csv (después de variantes_conocidas)
python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf   # → resultados/reporte_paciente_prueba.csv y .md
python analisis/reporte.py datos/ejemplos/paciente_variantes_nuevas.vcf --vep   # anota con VEP (envía coordenadas a Ensembl)
python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf --poblacion=amr   # agrega el riesgo familiar con la población de origen
python analisis/reporte.py datos/ejemplos/paciente_prueba.vcf --cobertura=datos/ejemplos/paciente_prueba.regions.bed   # agrega el reporte del mapeo
pytest pruebas/                            # pruebas automáticas (correrlas después de cada cambio)

streamlit run interfaz/app.py              # app principal: una sola página con 5 pestañas
# Cada sección también abre sola: streamlit run interfaz/ver_reporte.py (o ver_variantes, ver_proteinas, ver_estructura, ver_poblaciones)
```

## Estructura

| Ruta | Qué es |
|---|---|
| `analisis/variantes_conocidas.py` | Filtra ClinVar (4 genes, GRCh38), clasifica (con la ubicación respecto a los exones MANE: `ubicar_en_transcrito()`, que usa también `reporte.py`), anota región, núcleo del ITAM y cambio de aminoácido (BLOSUM62, Grantham), verifica la numeración contra FASTA/AlphaFold y une la conservación por posición. Genera el CSV y el VCF de prueba |
| `analisis/conservacion.py` | Reemplaza a `analizar_conservacion.py` de Bioinformática. `descargar`: baja los ortólogos de `ortologos.csv` por accesión y verifica taxón, gen, longitud y revisión. `alinear`: MAFFT L-INS-i, verifica que la fila humana sea idéntica a `datos/referencias`, y calcula la conservación por posición en dos niveles (mamíferos y vertebrados) con los huecos aparte |
| `analisis/reporte.py` | **VCF → reporte.** Control de calidad (FILTER, QUAL ≥ 20, DP ≥ 10), cigosidad, cruce con variantes conocidas, prioridad por reglas, enfermedad del gen e **interpretación por herencia** (`interpretar_gen`: compatible / posible heterocigoto compuesto / portador). Genera `.csv` y `.md` en `resultados/`. Tiene `generar_reporte(ruta)` para usarlo desde la interfaz |
| `analisis/modelo_patogenicidad.py` | **Random Forest de patogenicidad** (fases 1 y 1b de la capa de riesgo). `descargar`: proteoma humano revisado de UniProt → `datos/uniprot/proteoma_humano.tsv.gz` (ignorado por git) y `registro_descarga.txt`. `entrenar`: missense de todo ClinVar sin CD3, 18 características (cambio + región de UniProt), validación con `GroupKFold` por gen; genera `datos/modelo/probabilidad_cd3.csv` (las 13 756 missense posibles de las 4 proteínas), `calibracion_rf.csv` (likelihood ratio por tramo de `prob_rf` → PP3/BP4), `registro_modelo.txt` y `arbol_ejemplo.png`. `variantes_conocidas.agregar_prob_rf()` busca ahí la columna `prob_rf` (también para las de VEP) |
| `analisis/bayes_acmg.py` | **Marco bayesiano de ACMG** (fase 2 de la capa de riesgo): evidencias de cada variante (PVS1, PVS1_moderada, PM1, PM4, PP3/BP4 calibrados, BP7, BA1) → `evidencia_acmg`, `prob_posterior` y `clase_acmg`. No usa la clasificación de ClinVar. Lo usan `variantes_conocidas.py` (columnas del CSV y tabla a ciegas en la consola) y `reporte.py` (línea en las fichas; no cambia la prioridad) |
| `analisis/referencia.py` | **REF sin enviar datos.** `descargar`: secuencia de GRCh38 (Ensembl REST) del primer al último exón MANE de cada cromosoma ± 5 kb → `datos/referencias/grch38_regiones_cd3.fa` y `registro_grch38.txt`. `comprobar`: las 930 REF de ClinVar coinciden. `ref_del_genoma()` la usa `reporte.anotar()` para llenar `ref_genoma` |
| `analisis/cobertura.py` | **Reporte del mapeo.** Lee la salida de `mosdepth --by exones_MANE_GRCh38.bed --thresholds 10,20,30` (`.regions.bed[.gz]` y `.thresholds.bed[.gz]`) y da el estado por exón y por gen (`evaluar()`, `conclusion()`). `simular` genera el ejemplo. Lo usa `reporte.py` con `--cobertura` (`agregar_cobertura()`) |
| `analisis/vep.py` | Consulta la API REST de Ensembl: VEP (c./p. en el transcrito de ClinVar, SIFT, PolyPhen, gnomAD) y la secuencia de GRCh38 (para comprobar la REF). Lo usa `reporte.py` con `--vep`; `leer_respuesta_vep()` serviría igual para un VEP local en JSON |
| `analisis/poblaciones.py` | **Capa demográfica** (fase 3). `descargar`: frecuencias de gnomAD v4 (API GraphQL, exomas + genomas sumados) de todas las variantes de los 4 genes → `datos/gnomad/gnomad_cd3.csv` y `registro_descarga.txt`. `riesgo`: q por gen y población con las patogénicas de ClinVar → portadores ≈ 2q y afectados ≈ q² → `riesgo_por_poblacion.csv`. `agregar_frecuencias()` (columnas `en_gnomad`, `af_gnomad`, `af_max_poblacion`, `poblacion_max`) la usan `variantes_conocidas.py` y `reporte.py`; `riesgo_familiar()` da el riesgo de la pareja y del hijo |
| `pruebas/` | Pruebas con pytest: `test_variantes_conocidas.py` (HGVS → consecuencia, ClinVar, núcleo del ITAM con los datos reales) y `test_reporte.py` (genotipos, multialélicas, indels, calidad, prioridad y un VCF con los casos límite). `test_vep.py` (VEP sin internet, con la respuesta guardada) y `test_interfaz.py` (corre `app.py` con `AppTest`: ninguna pestaña falla, con cada proteína y los 2 pacientes simulados). `test_modelo_patogenicidad.py`, `test_bayes_acmg.py` y `test_poblaciones.py` (gnomAD con respuestas falsas, Hardy-Weinberg, regla del 3, PM2/BA1, riesgo familiar) `test_referencia.py` (secuencia de GRCh38 contra ClinVar), `test_cobertura.py` (mosdepth, estados, reporte del mapeo, portador con exones sin cubrir) `test_nmd.py` (NMD y fuerza de PVS1), `test_fase.py` (cis/trans con `|` y `PS`) y `test_splicing_mane.py` (ubicación con los exones MANE, casos de ClinVar, validación ciega y comparación con Bioinformática). `conftest.py` permite importar `analisis/` e `interfaz/` y corre cada prueba desde la carpeta principal |
| `interfaz/ver_variantes.py` | Chupetines por grupo clínico, filtros con casillas, ★ en el núcleo del ITAM, visor 3D por variante (truncante o puntual) |
| `interfaz/ver_proteinas.py` | Barras de regiones de `regiones.csv` |
| `interfaz/ver_estructura.py` | Modelo de AlphaFold por pLDDT o por regiones; resalta tirosinas canónicas del ITAM |
| `interfaz/app.py` | **App principal, una sola página**: encabezado con el aviso, desplegable "Acerca del proyecto" y `st.tabs` con 5 pestañas (Reporte del paciente, Variantes conocidas, Regiones, Estructura 3D, Poblaciones). Cada pestaña llama a `mostrar()` de su archivo |
| `interfaz/ver_poblaciones.py` | Portadores por gen y población: 4 paneles (uno por gen) con eje logarítmico común "1 de cada N", punto vacío = límite superior (regla del 3), y tabla por gen |
| `interfaz/comun.py` | Lo compartido por las secciones: `COLORES`, `CARRILES`, `NOMBRES`, `leer_regiones()`, `nombre_region()`, `carril()` |
| `interfaz/ver_reporte.py` | Subir un VCF (o elegir un paciente simulado) → resumen, fichas por prioridad, tabla y descarga `.csv`/`.md`. Solo muestra: la lógica está en `analisis/reporte.py` (`generar_reporte`, `escribir_markdown`) |
| `datos/regiones_funcionales/regiones.csv` | Regiones de las 4 proteínas, **curado a mano desde UniProt** |
| `datos/ortologos/` | `ortologos.csv` (**curado a mano**: accesión de UniProt de cada ortólogo y por qué se eligió). Lo demás lo genera `conservacion.py`: `<gen>_ortologos.fasta`, `<gen>_alineamiento.fasta`, `conservacion_por_posicion.csv`, `registro_descarga.txt` (fecha, release de UniProt, versión de cada secuencia) y `registro_alineamiento.txt` (versión y comando de MAFFT) |
| `datos/enfermedades/enfermedades_por_gen.csv` | **Curado por Bioinformática** (copia idéntica de `Proyecto_Bioinfo/.../results/entrega/`): enfermedad, OMIM, MONDO, herencia y validez de ClinGen por gen. Separado por `;` y con BOM (viene de Excel): leer con `sep=";", encoding="utf-8-sig"` |
| `datos/referencias/` | `exones_MANE_GRCh38.tsv`: **copia idéntica** de `Proyecto_Bioinfo/.../data/reference/exones_MANE_GRCh38.tsv` (Bioinformática, `clasificar_splicing_mane_1.py`; coordenadas de Ensembl REST, 1-based e inclusivas, cromosomas sin `chr`). Si Bioinformática lo cambia, volver a copiarlo (hay una prueba que compara con su entrega). FASTA canónicos de UniProt de las 4 proteínas (`<gen>_proteina.fasta`). CD3G y CD247 vienen de la descarga de Bioinformática (`Proyecto_Bioinfo/.../data/reference/`). Si falta uno, el código usa la secuencia de AlphaFold |
| `datos/estructuras/` | Modelos de AlphaFold `AF-<UniProt>-F1-model_v6.pdb` de las 4 proteínas |
| `datos/ejemplos/` | Generados: `variantes_conocidas.csv/.vcf` y la cobertura simulada `paciente_prueba.regions.bed` y `.thresholds.bed` (mosdepth escribe `.gz`; se guardan sin comprimir porque git ignora `*.gz`). Pacientes simulados: `paciente_prueba.vcf` (9 variantes, casi todas de ClinVar) y `paciente_variantes_nuevas.vcf` (5 que **no** están en ClinVar, para VEP: CD3E p.Tyr188Phe y p.Asp137His, CD3G p.Cys87Ser homocigota, una intrónica y un control de REF falsa) y `paciente_fase.vcf` (8 de ClinVar con genotipos en fase y `PS`: un caso trans, dos cis y uno en bloques distintos) |
| `pruebas/datos/` | `respuesta_vep_variantes_nuevas.json`: respuesta real de la API guardada, para que las pruebas de VEP no usen internet |
| `datos/gnomad/` | Generados por `poblaciones.py`: `gnomad_cd3.csv` (5 705 variantes, AC/AN total y por población), `registro_descarga.txt` y `riesgo_por_poblacion.csv` |
| `datos/clinvar/` | `variant_summary.txt.gz` (ignorado por git). `clinvar_CD3E.tsv` es una exportación vieja que ya no usa nadie |
| `resultados/` | Salidas generadas (ignorado por git) |
| `documentos/Bitacora.md` | Bitácora de octubre (la bitácora completa está en el proyecto de Claude.ai) |

## Convenciones (no romperlas)

- **Isoforma canónica de UniProt** siempre. **Numeración desde Met1** (precursor), como ClinVar/HGVS. Algunos artículos cuentan desde la proteína madura: CD3γ S148 aparece como S126.
- **Coordenadas genómicas en GRCh38.** En los VCF, cromosomas con prefijo `chr`.
- Columna `gen`: **símbolo HGNC** (`CD247`, no `CD3Z`).
- En `regiones.csv`: los motivos son `motif` (minúscula); la descripción del ITAM es exactamente `ITAM`, sin número; la transmembrana tiene descripción `helice`; las filas van ordenadas por posición.
- Transcritos de ClinVar: `NM_000732.6` (CD3D), `NM_000733.4` (CD3E), `NM_000073.3` (CD3G), `NM_198053.3` (CD247). Son los **MANE Select** (Bioinformática, con Ensembl REST: ENST00000300692.9, ENST00000361763.9, ENST00000532917.3, ENST00000362089.10).
- Los datos descargados no se editan a mano; lo derivado se genera con código. Los únicos archivos de `datos/` curados a mano son `regiones.csv`, `ortologos.csv` y `enfermedades_por_gen.csv` (este último, de Bioinformática).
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

- **Validación de numeración:** ClinVar, UniProt, `regiones.csv` y AlphaFold coinciden en los 4 genes (510 `ok` y 0 desajustes contra el FASTA canónico, en los 4 genes; las 4 secuencias son idénticas a las de AlphaFold).
- **Conservación** (`conservacion.py`, decidido el 30 de noviembre):
  - Especies: ratón, rata, vaca (mamíferos), pollo, *Xenopus tropicalis* y fugu (*Takifugu rubripes*). Fugu y no pez cebra porque el pez cebra no tiene CD3ε ni CD3γ/δ en UniProt; *X. tropicalis* y no *X. laevis* porque *X. laevis* es alotetraploide (dos copias de cada gen).
  - Accesiones fijas en `ortologos.csv`, no por búsqueda automática (la búsqueda devuelve isoformas cortas como la rata de CD247 de 137 aa). Regla: Swiss-Prot si existe; si no, TrEMBL completa del proteoma de referencia con longitud parecida; si quedan varias, se elige con el alineamiento y se anota en `nota`. Fuera del ratón casi todo es TrEMBL (predicciones).
  - **CD3γ/δ:** en aves, anfibios y peces CD3γ y CD3δ son un solo gen (el ancestral que en mamíferos se duplicó). La misma proteína γ/δ se alinea con CD3D y con CD3G. Por eso hay **dos niveles**: `cons_*_mamiferos` (ratón, rata, vaca: ortólogos 1 a 1) y `cons_*` (vertebrados, las 6 especies).
  - Columnas: `aa_ortologos` (`Mm:L Rn:L Bt:L Gg:L Xt:L Tr:-`), `cons_iguales`, `cons_similares` (BLOSUM62 > 0, ver abajo), `cons_comparables`, `cons_huecos`, `cons_iguales_mamiferos`, `cons_comparables_mamiferos`, `conservacion` (iguales/comparables), `conservada` y `nota_alineamiento`. **Un hueco no cuenta como "no conservado"**: la especie no es comparable en esa posición. La regla de `conservada` usa identidad exacta: L↔I↔V cuenta como distinto; `cons_similares` es solo informativa (no cambia la prioridad).
  - **Regla de "conservada"** (decidida el 5 de diciembre; `posicion_conservada()` y `MINIMO_COMPARABLES = 5` en `variantes_conocidas.py`): todas las especies comparables con el aminoácido humano y **≥ 5 de 6 comparables** (un solo hueco, así siempre hay ≥ 2 no mamíferas). Valores: `si`, `no`, `pocas_especies` (< 5 comparables) o vacío. Missense: 28/236 VUS, 1/10 benignas (CD3G p.Ala22Thr, péptido señal), 0/3 patogénicas. Con 6/6 serían 27 VUS y 0 benignas; con ≥ 4, 31 VUS.
  - **Conservación en la prioridad** (`reporte.py`): missense VUS/conflicto/sin clasificar **conservada en ITAM, transmembrana o Ig-like → Alta**; conservada fuera de esas regiones → Media con la conservación en el motivo. **Nunca baja la prioridad**: las 3 missense patogénicas (CD247 p.Gln70) están en una posición variable. Efecto sobre ClinVar: 19 VUS suben a Alta (además de las 3 del núcleo), ninguna benigna; entre ellas cisteínas del Ig-like (CD3G C46/C87, CD3E C49) y el aspartato transmembrana de CD3ε (D137), clave para ensamblar con el TCR.
  - Alineamiento poco confiable (`nota_alineamiento`): CD3E 24–33, inserción humana respecto al ratón; las 3 entradas de rata en UniProt son predicciones que no coinciden entre sí (se eligió D4A5M2, como el ratón; la RefSeq NP_001101610.2 trae 8 aa más).
  - Los 20 Y y 20 L/I del núcleo quedan alineados sin huecos en las 7 especies. En fugu el núcleo cambia a L/V conservadores: CD3ε Y188-x-x-**L** y Y199-x-x-**V**, CD3ζ Y83-x-x-**V** y Y123-x-x-**L**; en rana CD3ε I191→L.
- **Splicing** (`consecuencia_intronica()`, decidido el 5 de diciembre): `splicing` = ±1/±2 (GT del donador, AG del aceptor) o un rango que cruza del exón al intrón; `region_splicing` = resto de la secuencia consenso, **donador +3 a +6 y aceptor −3** (GT-RAGT / YAG), prioridad Media; más lejos = `intronica`. Con ClinVar: donador +3..+6 y aceptor −3 = 2 patogénicas, 12 VUS, 2 benignas; aceptor −4..−8 y donador +7/+8 = 56 de 62 benignas (por eso no se incluyen). Desde el 6 de diciembre la ubicación se decide **por coordenadas** (ver abajo); `consecuencia_intronica()` queda de respaldo cuando no hay coordenadas.
- **Ubicación con los exones MANE** (6 de diciembre; `ubicar_en_transcrito()` en `variantes_conocidas.py`, columnas `splicing_mane` y `posicion_splicing`). Exones de Bioinformática (`datos/referencias/exones_MANE_GRCh38.tsv`). Categorías: `sitio_canonico` (±1/±2, o deleción que cruza el borde) → consecuencia `splicing`, Alta; `region_splicing` (**nuestra ventana +3..+6 / −3**, no la de Bioinformática +3..+8 / −3..−8: decidido por Santiago) → Media, "puede afectar el splicing (revisar)"; `borde_exon` (1 a 3 bases del exón junto a un borde) → **solo nota en el motivo**, no cambia la prioridad; `exonica`; `intronica` → Baja; `upstream`/`downstream` (antes del exón 1 o después del último) → Baja. Reglas: (1) si la proteína cambia, manda esa consecuencia (CD247 p.Gln101Ter, base 1 del exón 5, sigue nonsense, con la nota); (2) hebra −: se trabaja con −posición; (3) deleciones: la base más grave del rango; inserciones: la menos grave de las 2 vecinas (entre la última base del exón y el +1 el GT sigue entero); (4) el exón 1 no tiene aceptor ni el último donador. En `reporte.py` también ubica las variantes del paciente sin ClinVar ni VEP (`prioridad_por_ubicacion()`: canónico Alta, región Media, intrónica/fuera Baja, exónica Media "falta anotarla"). Ojo: sin VEP no se comprueba la REF, así que la intrónica de REF falsa del paciente simulado sale Baja.
  - Contra Bioinformática (68 patogénicas + 500 benignas): coinciden 501; difieren 67 benignas, 66 por su ventana más ancha y CD3E c.-112G>A (su script marca "aceptor −6" antes del exón 1: es el promotor). Hay una prueba que lo vigila. CD3E c.568-3dup queda intrónica: el VCF la corre a la izquierda dentro de una fila de T (−8/−7), la HGVS a la derecha (−3); la base −3 no cambia.
- **AlphaFold** (monómero por proteína): sirve para Ig-like y transmembrana. La cola citoplasmática (donde están los ITAM) tiene pLDDT bajo y es desordenada: ahí se interpreta con la región, no con la forma 3D.
- **Herencia** (`interpretar_gen()` en `reporte.py`, 5 de diciembre): las 4 enfermedades (IMD19, IMD18, IMD17, IMD25) son **autosómicas recesivas** (ClinGen: definitiva). Solo cuentan las variantes que pasan la calidad, y la nota va solo en las de prioridad Alta. Por gen: alguna Alta homocigota → compatible; ≥ 2 Alta heterocigotas → posible heterocigoto compuesto (confirmar la fase: lecturas largas o padres); 1 Alta + alguna Media → portador, revisar la Media; 1 Alta sola → portador (salvo una segunda variante no detectada); cigosidad desconocida → no se decide. Otra herencia → "interpretar a mano".
- **Fase** (6 de diciembre; `fase_del_alelo()`, `relacion_de_fase()` e `interpretar_gen()` en `reporte.py`): con lecturas largas, Clair3/WhatsHap escriben el genotipo con `|` (`0|1` = ALT en la copia 2, `1|0` = copia 1) y el bloque de fase en `PS`. Columnas `copia` (1/2, solo heterocigotas en fase) y `bloque_fase` (sin `PS` → `sin_PS`: según la especificación de VCF, todos los genotipos en fase son un solo bloque). Solo se comparan variantes del **mismo bloque**. Reglas: ≥ 2 Alta con algún par en **trans** → compatible (heterocigoto compuesto confirmado); todas en **cis** → portador (la otra copia está sana); sin fase o en bloques distintos → posible compuesto, como antes (y se dice si son bloques distintos). 1 Alta + Media: Media en cis → portador (aunque fuera dañina); en trans → portador, revisar la Media ("está en la OTRA copia"). El riesgo familiar usa el estado resultante. Ejemplo `paciente_fase.vcf`: CD3E trans → compatible; CD3G 2 Alta en cis → portador; CD3D Media en cis → portador; CD247 en bloques distintos → posible compuesto.
- **VEP** (5 de diciembre; `--vep` en `reporte.py`, casilla en `ver_reporte.py`): se eligió la **API REST** (Santiago). Solo se envían las variantes de los 4 genes que no están en ClinVar, y solo si se pide; el aviso de privacidad sale en la consola y en la interfaz. Con un paciente real habría que usar VEP local (~25 GB). Decisiones: (1) transcrito = el de ClinVar (`refseq=1`, prefijo NM sin versión; si no, MANE Select); (2) el cambio de VEP pasa por `variantes_conocidas.anotar_proteina()`, así que aplica las mismas reglas que ClinVar (consecuencia, región, ITAM, conservación, splicing); (3) **VEP no comprueba la REF** (ni con `check_ref=1` en REST: anota con la base del genoma), así que se compara con GRCh38: desde el 6 de diciembre con la secuencia guardada (`referencia.py`, sin internet y para todas las variantes, con o sin VEP); `vep.consultar_referencia()` solo para las que caen fuera de ella; si no coincide → No evaluable ("¿VCF en GRCh37?") y no se copia la anotación; (4) **BA1** de ACMG: frecuencia en gnomAD > 5 % → Baja (solo le gana una patogénica de ClinVar); (5) frecuencia buscada con el alelo de VEP (la inserción C>CT es "T"); (6) si la API falla, el reporte sigue sin VEP y lo avisa. SIFT y PolyPhen se muestran pero no cambian la prioridad. La indel `C>CT` de CD3G 118353524 es un homopolímero de 26 T (rs35577555): justo el error típico de Nanopore.
- **REF local** (6 de diciembre; `referencia.py`): la REF de cada variante del paciente se compara con la secuencia de GRCh38 guardada en el repositorio (11:118299730-118360161 y 1:167425640-167523529, Ensembl release 116). Se pidió una sola vez a Ensembl con coordenadas fijas: **no sale ningún dato del paciente**. Las 930 REF de ClinVar coinciden. Así el control de REF falsa sale No evaluable también sin VEP.
- **Reporte del mapeo** (6 de diciembre; `cobertura.py`): entrada = salida de mosdepth por exón MANE. Reglas **provisionales** (justificarlas con Bioinformática para Nanopore): base cubierta con ≥ 10 lecturas (igual que DP ≥ 10 de una variante); exón cubierto si ≥ 95 % de sus bases lo están (la media sola esconde huecos: el exón 2 simulado de CD3E tiene 18× de media y solo 66 % ≥ 10×); sin archivo de umbrales, media ≥ 20×. Gen evaluable (todos los exones), parcial (algunos) o no evaluable (ninguno, o no está en el archivo). Se cuentan también los exones de UTR. En el reporte: sección "Reporte del mapeo" (también sin cobertura: dice que no se puede saber qué quedó sin mirar), columna `cobertura` en la interpretación por gen, y en un **portador con exones sin cubrir** la nota de herencia avisa que la segunda variante podría estar ahí. Simulación: CD3E exón 2 con hueco, CD247 exones 2 y 3 a ~6–7× (CD247 sin variantes pero parcial: "no se puede descartar").
- **Genoma (WGS) y no transcriptoma:** los genes CD3 solo se expresan en linfocitos T. Mapear contra **GRCh38 completo** y después extraer la región; mapear solo contra los 4 genes genera variantes falsas. CD3D, CD3E y CD3G están juntos en 11q23.3; CD247 en 1q24.2.
- **Cambio de aminoácido** (6 de diciembre; `cambio_aminoacido()` en `variantes_conocidas.py`, solo missense): columnas `aa_alt`, `blosum62` (de Biopython), `grantham` y `tipo_cambio`. Grantham se **calcula con su fórmula** (composición, polaridad y volumen de cada aminoácido; `PROPIEDADES_GRANTHAM`) en vez de copiar la tabla: da los valores publicados ±1 (C↔W 214 contra 215). Clases de Li, Wu y Luo (1984): ≤ 50 conservador, 51–100 moderadamente conservador, 101–150 moderadamente radical, > 150 radical. `cons_similares` = especies comparables con BLOSUM62 > 0 respecto al humano (L↔I↔V, F↔Y, D↔E, K↔R, S↔T). **No cambian la prioridad** (Santiago lo decide con el Random Forest). Con ClinVar: mediana de Grantham 112 en las 3 patogénicas missense y 61 en las 10 benignas; VUS missense "todas parecidas" (≥ 5 comparables) 59 contra 28 "todas iguales". Límite: Leu→Pro sale moderadamente conservador (98) aunque la prolina rompe hélices; CD3E p.Tyr188Cys sale radical (194).
- **Random Forest** (6 de diciembre; `modelo_patogenicidad.py`). Entrenamiento: missense de ClinVar con ≥ 1 estrella, una base, un solo gen, **sin los 4 genes CD3**, patogénica/probablemente patogénica contra benigna/probablemente benigna: 202 103 leídas, **187 856 ubicadas en la isoforma canónica de UniProt** (el aminoácido de ClinVar coincide con el de UniProt en esa posición; 14 247 descartadas), 59 013 contra 128 843, 14 734 genes. `RandomForestClassifier(n_estimators=300, min_samples_leaf=50, class_weight="balanced", random_state=0)`.
  - **Fase 1** (solo el cambio de aminoácido, 12 características: BLOSUM62, Grantham, hidrofobicidad de Kyte-Doolittle, volumen, carga, prolina, glicina, cisteína, aromático): ROC-AUC 0.762, **idéntico a la proporción de patogénicas por cambio** (0.762): como solo depende del par (aa_ref, aa_alt), es una matriz de sustitución aprendida de ClinVar (380 valores). Le gana a Grantham (0.673) y BLOSUM62 (0.685).
  - **Fase 1b** (+ 6 de posición, de UniProt release 2026_04: posición relativa, péptido señal, transmembrana, dominio, sitio modificado, cisteína de puente disulfuro): **ROC-AUC 0.792 ± 0.011** con GroupKFold por gen. Importancia: Grantham 0.22, BLOSUM62 0.16, posición relativa 0.12, cambio de hidrofobicidad 0.11, dominio 0.05, transmembrana 0.05; sitio modificado 0.00 y péptido señal 0.002 (casi no hay variantes de entrenamiento ahí).
  - **"Región desordenada" quitada** (Santiago, 6 de diciembre): daba 0.818, pero la anotación de UniProt (MobiDB-lite, automática) está en las colas de CD3E y CD247 y no en las de CD3D y CD3G, y la misma tirosina del ITAM valía 0.81 en CD3D y 0.42 en CD3E. Sin ella, las 12 Tyr→Cys del núcleo del ITAM dan ~0.82 en las 4 proteínas (hay una prueba que lo vigila). Alternativa futura: pLDDT de AlphaFold (proteoma humano ~5 GB).
  - En CD3 (solo referencia, 3 patogénicas contra 10 benignas): AUC 0.73 → 0.77. Medianas en VUS por región, fase 1 → 1b: péptido señal 0.41 → 0.31, Ig-like 0.50 → 0.65, transmembrana 0.54 → 0.79, ITAM 0.48 → 0.59. VUS ≥ 0.5: 126 de 236 (21 además conservadas). Núcleo del ITAM: Leu→Pro 0.92/0.91, Tyr188Cys 0.82. Cisteínas del Ig-like (CD3G C46R/C87R, CD3E C98R) 0.99. Límite que queda: CD3E p.Trp20Gly (péptido señal) 0.84 y la benigna CD247 p.Phe24Cys 0.77.
  - **No cambia la prioridad** (se muestra al lado de las reglas). No sabe de conservación ni de la función del ITAM: eso lo ponen las reglas.
- **Marco bayesiano de ACMG** (6 de diciembre; `bayes_acmg.py`, Tavtigian 2018 y 2020). Previa 0.10; factores 350^(puntos/8): apoyo ×2.08 (1 punto), moderada ×4.33 (2), fuerte ×18.7 (4), muy fuerte ×350 (8). **La clase se decide por puntos** (≥ 10 patogénica, 6–9 probablemente patogénica, 0–5 VUS, −1 a −6 probablemente benigna, ≤ −7 benigna): son los mismos cortes que la probabilidad (0.99, 0.90, 0.10, 0.001), pero con la probabilidad hubo errores de redondeo en los bordes (6 puntos = 0.89996; −7 puntos = 0.00066, que con 3 decimales daba 0.001).
  - Evidencias: PVS1 (nonsense, frameshift, splicing ±1/±2; en el splicing sin graduar por el exón que se salta; en nonsense/frameshift graduado por NMD, ver abajo), PVS1_moderada (pérdida del inicio), PM1 (missense en el núcleo del ITAM), PM4 (inframe y pérdida del stop), PP3/BP4 (Random Forest), BP7 (sinónima e intrónica profunda), PM2_apoyo (no está en gnomAD; ver fase 3), BA1 (gnomAD > 5 %). **No se usan** (Santiago): la conservación (en ACMG es parte de PP3 y no se puede calibrar) ni la región de splicing +3..+6/−3 (falta un predictor tipo SpliceAI). **No cambia la prioridad** (Santiago): se muestra al lado.
  - **Calibración del Random Forest** (medida, no supuesta; `calibrar()` con las predicciones de la validación cruzada por gen): LR por tramo de `prob_rf` 0.07, 0.19, 0.33, 0.52, 0.79, 1.23, 1.92, 3.36, 6.27, 26.7 → BP4 moderada (< 0.2), BP4 apoyo (0.2–0.3), nada (0.3–0.7), PP3 apoyo (0.7–0.8), PP3 moderada (0.8–0.9), PP3 fuerte (≥ 0.9).
  - **PVS1 y NMD** (6 de diciembre; `predecir_nmd()` en `variantes_conocidas.py`, columnas `nmd` y `nota_nmd`; `evidencia_pvs1()` en `bayes_acmg.py`; árbol de ClinGen, Abou Tayoun 2018). El stop prematuro (PTC) escapa del NMD si cae en el **último exón** o en los **últimos 50 nt del penúltimo**; posición calculada en el ARN maduro con los exones MANE (hebra − incluida). Nonsense: el PTC es la variante. Frameshift: con `fsTer`N (VEP) se avanza 3·(N−1) nt; ClinVar escribe solo `p.Thr43fs`, así que se usa el inicio del corrimiento y se avisa. Si escapa: **PVS1_fuerte** (×18.7) si se pierde > 10 % de la proteína o parte de un ITAM (región crítica), si no **PVS1_moderada**; si se degrada o no se sabe: PVS1 completo. En ClinVar escapan 6, y las 6 pierden parte de un ITAM → PVS1_fuerte → **VUS** (antes probablemente patogénicas): CD3D p.Arg153Ter, p.Arg155Ter y p.Leu152fs (último exón), CD3E p.Lys177fs, CD247 p.Gln143Ter y **p.Lys136fs (patogénica en ClinVar)** (penúltimo exón, < 50 nt). Es lo que da la guía: PVS1_fuerte + PM2 = 5 puntos; harían falta datos funcionales (PS3) o de segregación. El reporte lo explica en la línea de ACMG.
  - **Validación a ciegas contra ClinVar** (930): 0 benignas en probablemente patogénica y 0 patogénicas en (probablemente) benigna (prueba automática). Patogénicas (con gnomAD, exones MANE y NMD): 59 de 68 probablemente patogénicas; las otras 9 quedan en VUS: las 3 missense de CD247 Q70, 4 pérdidas del inicio, CD3D c.274+5G>A (región de splicing) y CD247 p.Lys136fs (escapa del NMD). La deleción de 17 pb de CD3G ya es probablemente patogénica (PVS1 + PM2). Benignas: 24 benignas, 404 probablemente benignas, 72 VUS. VUS de ClinVar: 275 siguen VUS, 29 probablemente benignas y 6 probablemente patogénicas (con el PM2 "muy rara", ver abajo; antes 254 / 50 / 6).
  - **CD3D p.Leu152Pro y CD3G p.Leu174Pro** (VUS en ClinVar): PM1 + PP3 fuerte = 6 puntos → **probablemente patogénicas** (0.900). CD3E p.Tyr188Cys: PM1 + PP3 moderada = 4 puntos → VUS (0.676).
- **Capa demográfica** (fase 3, 6 de diciembre; `poblaciones.py`). Fuente: **gnomAD v4** (`gnomad_r4`, exomas + genomas sumados) por la API GraphQL; solo se envían los nombres de los 4 genes. Decisiones de Santiago: **q = suma de AC/AN de las patogénicas/probablemente patogénicas de ClinVar** que están en gnomAD (no las VUS ni las truncantes nuevas) y **población opcional** en el reporte.
  - Hardy-Weinberg (autosómica recesiva): portadores = 2q(1 − q), afectados = q². Si no se vio ningún alelo patogénico: **regla del 3**, q < 3/N con N = mediana de AN del gen en esa población (punto vacío en la gráfica, "<" en el texto). Amish casi sin datos: se oculta.
  - Riesgo familiar (`riesgo_familiar()`, solo con `--poblacion`): pareja portadora ≈ 2q; hijo afectado = 2q × 1/4 si el paciente es portador, 2q × 1/2 si tiene las dos copias alteradas (compatible). En "posible heterocigoto compuesto" no se calcula (falta la fase).
  - Portadores (1 de cada N), total / Latina-americana mezclada (`amr`): CD3D 5 630 / 4 978; CD3E 8 934 / 12 811 (Medio Oriente 595); CD3G 2 046 / 1 949 (Asia oriental 658); CD247 1 815 / 2 143 (finlandesa 562, casi todo **p.Gln101Ter**). `amr` tiene ~44 000 alelos: un solo alelo mueve mucho el resultado.
  - Ojo: en CD3G buena parte de q son p.Lys71fs y p.Trp72fs, de una base en una zona repetitiva: posibles artefactos de secuenciación que inflan q (avisado en la interfaz). Las poblaciones de gnomAD son grupos de ancestría genética, no nacionalidades.
  - **PM2_apoyo** (ClinGen 2020) en `bayes_acmg.py`: la variante no está en gnomAD, **solo para consecuencias con cobertura de exoma** (codificantes y splicing). Sin esa restricción 146 benignas intrónicas profundas/UTR pasaban de probablemente benignas a VUS. Quedan 55 sinónimas que pasan a VUS (BP7 −1 + PM2 +1 = 0), aceptado. **Revisión del 6 de diciembre:** PM2 también si la variante está en gnomAD pero es muy rara (`FRECUENCIA_RARA` = 0.05 % en el grupo continental más alto; frecuencia máxima creíble de Whiffin 2017 para una enfermedad recesiva de ≤ 1/1 000 000 con un alelo que explique hasta la mitad de los casos). Antes, CD3D p.Leu152Pro (0.01 %) no recibía PM2 y p.Tyr171Ter (ausente) sí. No se aplica a sinónimas presentes (si no, 110 benignas pasaban a VUS). Efecto (comprobado regenerando el CSV): 246 variantes más reciben PM2, pero solo cambia la clase de 22: **21 VUS de ClinVar y 1 sin clasificar pasan de probablemente benignas a VUS** (PM2 +1 compensa BP4 −1). Benignas y patogénicas sin cambio de clase; ninguna pasa a probablemente patogénica.
  - **BA1**: frecuencia > 5 % en el grupo continental más alto (`af_max_poblacion`: afr, amr, eas, nfe, sas) o en la de VEP.
  - Validación a ciegas con gnomAD: benignas 24 B, 404 LB, 72 VUS, 0 LP; patogénicas 59 LP, 9 VUS, 0 (L)B.
- **Machine learning:** con los 4 genes no hay datos (3 missense patogénicas y 10 benignas). Plan: Random Forest **entrenado con las missense de todo ClinVar** (patogénica/probablemente patogénica contra benigna/probablemente benigna), con características del cambio de aminoácido (BLOSUM62, Grantham, tamaño, hidrofobicidad, carga, Pro/Gly/Cys, posición relativa), validado con `GroupKFold` por gen y ROC-AUC, y aplicado a las VUS de CD3. Para lo demográfico (sugerencia del profesor): modelo **bayesiano** con datos públicos agregados (prevalencia por población como previa, *odds ratios* de SNP de riesgo del GWAS Catalog y frecuencias de gnomAD). Ojo: las patogénicas de ClinVar en CD3D/E/G causan inmunodeficiencias monogénicas raras (tipo SCID); el riesgo poblacional aplica a SNP comunes (CD247 tiene asociaciones con autoinmunidad), que son otro tipo de variante.

## Resultados actuales (ClinVar, noviembre de 2026)

930 variantes en los 4 genes (GRCh38): 68 patogénicas, 500 benignas, 310 VUS, 31 en conflicto y 21 sin clasificar. Son 927 + 3 de CD3G que ClinVar lista como `CD3G;LOC126861358` (incluidas desde el 30 de noviembre).

- Patogénicas: 22 nonsense, 21 *splicing* (±1/±2 o rango que cruza el borde, con la deleción de 17 pb de CD3G), 1 región de *splicing* (CD3D c.274+5G>A), 17 frameshift, 4 pérdida del inicio, **solo 3 missense** (las 3 en CD247 Q70, con 0 estrellas en ClinVar y origen "somatic").
- **Validación ciega** (`test_reporte.py` y `test_splicing_mane.py`): ocultando la clasificación de ClinVar, `prioridad()` deja 0 de 68 patogénicas en Baja y 0 de 500 benignas en Alta. Alta/Media/Baja: patogénicas 64/4/0, benignas 0/11/489 (antes de los exones MANE: 63/5/0 y 0/17/483).
- **236 missense VUS** (las 234 de Bioinformática + CD3G p.Val124Gly y p.Tyr134His): el aporte principal de la herramienta es ayudar a interpretarlas. Ninguna VUS es de pérdida del inicio (antes se contaban 3 por error: p.Met119Thr, p.Met158Ile, p.Met123Leu).
- 6 variantes descritas solo en coordenadas genómicas: ya no queda ninguna `solo_genomica`. La patogénica de CD3G (`NC_000011.10:g.118349744_118349760del`) cruza el aceptor del exón 3 → `splicing`; las 5 benignas están en el promotor → `upstream`.
- Consecuencias (930): 319 intrónicas, 263 missense, 191 sinónimas, 34 UTR 3′, 27 splicing, 26 nonsense, 21 región de splicing, 20 frameshift, 9 UTR 5′, 9 upstream, 5 inframe, 4 pérdida del inicio, 1 downstream, 1 pérdida del stop. Por ubicación: 23 en `borde_exon` (6 benignas, 1 patogénica: p.Gln101Ter).
- En el núcleo del ITAM: CD3E p.Tyr188Cys (Y1, VUS), CD3D p.Leu152Pro (L1, VUS), CD3G p.Leu174Pro (L2, VUS), CD3G p.Tyr171His (Y2, conflicto), CD3G p.Tyr171Ter (Y2, patogénica), CD3D p.Leu152fs (L1, VUS). Las 6 están en posiciones idénticas en las 6 especies.
- **Conservación de las 236 VUS missense** (7 especies): mamíferos 3/3 en 130; vertebrados todas iguales en 31 (27 con las 6 comparables), ≥ 2/3 en 81, entre 1/3 y 2/3 en 73, < 1/3 en 46, sin comparables en 5 (todas en CD3E 24–33).
- **65 VUS missense en ITAM:** ratón y rata iguales en 57 (Bioinformática tenía 50; +7 por la rata canónica de CD247), pero **solo 11 idénticas en las 6 especies**: CD3D p.Leu152Pro, CD3G p.Leu174Pro, CD3E p.Tyr188Cys (las 3 del núcleo), y CD3D p.Gln140Lys/Glu, CD3G p.Leu153Pro y p.Pro162Thr, CD3E p.Pro181Arg, p.Pro184Ser y p.Arg196Gln, CD247 p.Met158Ile.
- **Contra Bioinformática** (solo humano, ratón y rata, misma regla): cambian 14 de 234 VUS. 13 de CD247 (posiciones 79–97) pasan de 2/3 a 3/3 por la rata canónica; CD3E p.Gln33His pasa de 2/3 a 1/3 por la otra secuencia de rata.
- Ojo: las 3 missense patogénicas (CD247 p.Gln70Trp/Leu/Tyr) están en una posición poco conservada (Q en mamíferos de laboratorio; P, D, S, N en las demás). La conservación sola no las habría señalado.

## Trabajo de las compañeras (resúmenes; los originales no están en el repositorio)

**"Inicio de Proyecto 7 Nov" (Bioinformática, María José).** Ambiente `bioinfo` (Python 3.11, pandas, Biopython, requests, BLAST); estructura `data/`, `src/`, `results/`; descarga por API de UniProt (FASTA y JSON) de los 4 genes; conteo de ClinVar con `awk` (927, igual que aquí). Pendiente suyo: OMIM (requiere clave de API; mientras tanto `PhenotypeList` de ClinVar trae la enfermedad).

**Informe de análisis de VUS.** De 307 VUS → 234 missense → conservación con ortólogos y MAFFT (3 especies: 145 conservadas 3/3, 35 en 2/3, 54 no) → 65 en ITAM → **50 conservadas 3/3 y en ITAM** → análisis fisicoquímico → 3 en el núcleo del motivo: CD3D p.Leu152Pro, CD3G p.Leu174Pro, CD3E p.Tyr188Cys. **Sus 234 VUS missense son las mismas de `variantes_conocidas.csv` (verificado por VariationID)**; el CSV tiene además las 2 de `CD3G;LOC126861358`. Problemas: no hay scripts ni comandos registrados (especies, accesiones, versión y parámetros de MAFFT, regla de "conservado"); 3 especies es poco informativo; dice "residuo inmediatamente después de Y" cuando la L/I está en Y+3; está redactado en tercera persona.

Cuando lleguen sus documentos o scripts, van en `documentos/` (por ejemplo `documentos/bioinformatica/`) y se deben integrar al repositorio.

### Avance de Bioinformática del 5 de diciembre (commit `50122d4`)

Bitácoras `Avance_Bioinfo_5del12.docx` y `Bit_ProcesoCompleto_Bioinfo.docx` (leer con el script de `docx` o python-docx; no hay pandoc); scripts nuevos en `.../Proyecto_Bioinfo/src/`; resultados en `.../results/{variantes_clinicas,conservacion,entrega}/` y `Carpetas_Datos_Generados/Enfermedades/`.

- **Aprovechable:** tabla de enfermedades por gen (`results/entrega/enfermedades_por_gen.csv`, separador `;`, con BOM): IMD19 (CD3D), IMD18 (CD3E), IMD17 (CD3G), IMD25 (CD247), OMIM, MONDO, **herencia autosómica recesiva en los 4**, validez ClinGen definitiva. Sus regiones del JSON de UniProt coinciden exactamente con `regiones.csv`. `anotaciones_funcionales.tsv` trae puentes disulfuro, glicosilaciones y residuos modificados. Controles positivos/negativos (`base_controles_FPCB.tsv`, `controles_missense_FPCB.tsv`): idea usada para la validación ciega.
- **Problemas (para avisarles):** (1) no reproducible: `consolidar_entrega_bioinformatica.py` necesita `variantes_VUS_GRCh38.tsv`, `comparacion_tres_clases_variantes.tsv` y `fenotipos_por_variante.tsv`, que no están, y su salida `tabla_maestra_variantes.tsv` tampoco; faltan los scripts de clasificación, alineamiento y comparación de 3 clases; `mapear_variantes_regiones.py` termina con una línea `PY` suelta (NameError). (2) La comparación de conservación mezcla consecuencias (177 de 187 controles negativos son sinónimas; incluye nonsense/frameshift): solo tiene sentido con missense. (3) `parse_protein` cuenta `p.Met1` como missense: 4 de sus 7 "missense patogénicas" son pérdida del inicio. (4) Alineamientos sin MAFFT ("con Biopython", método sin documentar), solo mamíferos (vaca, perro, ratón, rata) y con secuencias TrEMBL problemáticas (perro CD247 con ~60 aa extra al N-terminal, vaca CD247 con inicio aberrante). `conservacion.py` ya los reemplaza. (5) Sigue sin empezar el pipeline Nanopore → VCF.

### Clasificación de splicing con exones MANE (6 de diciembre, commit `fbbc58f`)

Archivos de Bioinformática en `Proyecto_Bioinfo/Carpetas_Datos_Generados/Proyecto_Bioinfo/`, sin cambios:

| Ruta | Contenido |
|---|---|
| `src/clasificar_splicing_mane_1.py` | Genera todo lo demás. Exones en el diccionario `MANE` del script (Ensembl REST, 1-based e inclusivas). Clasifica con `Start`/`Stop` de ClinVar. Reproducible (Santiago lo comprobó byte a byte) |
| `data/reference/exones_MANE_GRCh38.tsv` y `.bed` | Exones de CD3D (5), CD3E (9), CD3G (7) y CD247 (8) con hebra y transcrito. El BED es 0-based y usa `chr1`/`chr11` |
| `results/entrega/*_splicing_MANE.tsv` | Patogénicas (68) y benignas (500) con `Clasificacion_splicing` (`sitio_canonico`, `region_splicing` +3..+8 / −3..−8 y 1–3 bases del exón, `intronica_profunda`, `no_aplica`, `no_asignable`), `Posicion_splicing`, `Cruza_borde_exon_intron`…; resumen y motivos de las 5 no asignables (promotor) |

Comprobado: las 329 intrónicas de una base coinciden en ±k con la HGVS y las 482 codificantes caen en un exón. **Para avisarles:** el script pone aceptor antes del exón 1 y donador después del último (ahí no hay splicing); afecta a CD3E c.-112G>A (promotor, sale `region_splicing`).

### Carpeta `Proyecto_Bioinfo/` (agregada el 30 de noviembre; trabajo de las compañeras)

Copiada tal cual; **todavía no está integrada** al resto del repositorio (tiene su propia estructura y nombres).

| Ruta | Contenido |
|---|---|
| `Proyecto_Bioinfo/Bitacoras/` | `Inicio_de _Proyecto_7_Nov.docx` y `Informe_analisis_VUS_TCR_CD3.docx`: los dos documentos resumidos arriba. Son `.docx`: para leerlos usar `pandoc archivo.docx -t markdown` o python-docx |
| `Proyecto_Bioinfo/Carpetas_Datos_Generados/Proyecto_Bioinfo/` | Proyecto de María José (Bioinformática): `data/reference/` (UniProt) y `data/clinvar/` |
| `Proyecto_Bioinfo/Carpetas_Datos_Generados/proyecto_TCR_CD3/` | Análisis de VUS (ver abajo) |
| `.../proyecto_TCR_CD3/scripts/` | `analizar_conservacion.py` (hay también un `.py.save`, copia de respaldo del editor), `anotar_regiones.py`, `analizar_cruce.py`, `analizar_cambios_aa.py`, `mapear_posicion_ITAM.py`, `analizar_motivo_ITAM.py` |
| `.../proyecto_TCR_CD3/datos/` | Tablas intermedias de ClinVar en `.txt`, varias aparentemente duplicadas (`todas_variantes.txt` y `todas_variantes_CD3.txt`, `variantes_GRCh38.txt` y `variantes_GRCh38_CD3.txt`, del mismo tamaño) |
| `.../proyecto_TCR_CD3/resultados/secuencias/` | FASTA humanos de los 4 genes (de RefSeq, idénticos a los de UniProt) y ortólogos de **ratón y rata** |
| `.../proyecto_TCR_CD3/resultados/alineamientos/` | Alineamientos MAFFT humano/ratón/rata por gen |
| `.../proyecto_TCR_CD3/resultados/` | Conservación de las VUS missense, anotación por regiones y las 50 VUS conservadas en ITAM con su mapeo en el motivo. **La conservación ya la reemplaza `analisis/conservacion.py`** |

Hay **dos copias más de ClinVar** (`.../datos_crudos/variant_summary.txt.gz.1` y `.../data/clinvar/variant_summary.txt.gz`, 437 MB cada una), ignoradas por git. Son iguales entre sí (versión del 1 de noviembre) pero **no** a la de `datos/clinvar/` (23 de noviembre); dan los mismos 927 registros. Sobran.

Para la auditoría: revisar si los scripts corren, de qué archivos dependen (rutas), cómo definen "conservado", si usan las mismas regiones que `regiones.csv`, y qué parte se puede integrar a `analisis/` como paso reproducible. Las 3 especies son humano, ratón y rata: muy cercanas, por eso "conservado 3/3" es poco informativo; conviene agregar especies más lejanas (ave, anfibio, pez).

## Pendientes

**Hecho el 30 de noviembre (auditoría inicial; commit `172d4f9`, salvo lo marcado)**
- [x] Auditoría del repositorio y de `Proyecto_Bioinfo/`. Los 2 scripts de `analisis/` y los 5 de Bioinformática corren y reproducen sus salidas.
- [x] `consecuencia()`: `perdida_inicio` solo para `p.Met1` (antes `p.Met119Thr`, `p.Met158Ile` y `p.Met123Leu` salían como pérdida del inicio y con prioridad Alta).
- [x] `leer_clinvar()`: acepta símbolos múltiples como `CD3G;LOC126861358` (+3 VUS de CD3G).
- [x] `nucleo_itam()`: empareja Y1/Y2 dentro de cada ITAM y avisa si un ITAM no tiene exactamente 2 YxxL/I.
- [x] `prioridad()`: `perdida_stop` → Media ("la proteína se alarga"); `solo_genomica` y `otra` → Media ("revisar a mano"); solo sinónimas, intrónicas y UTR dicen "no cambia la proteína".
- [x] `ver_variantes.py`: "sin revisión" en lugar de "nan ★" cuando ClinVar no trae nivel de revisión.
- [x] *(Commit `29a0425`.)* `CD3G_proteina.fasta` y `CD247_proteina.fasta` en `datos/referencias/`, copiados de `Proyecto_Bioinfo/.../data/reference/` (UniProt P09693 y P20963, isoforma canónica, 182 y 164 aa). Las 4 proteínas usan ahora "secuencia de FASTA"; `variantes_conocidas.csv` y `.vcf` no cambian.
- [x] *(Commit `e7def01`.)* `analisis/conservacion.py`, `datos/ortologos/` (7 especies, canónicas, con accesiones y justificación), MAFFT v7.526 en `environment.yml`, 8 columnas de conservación en `variantes_conocidas.csv` (las columnas viejas y el VCF no cambian). Ver "Conservación" en Biología y los resultados arriba.

**Hecho el 5 de diciembre**
- [x] `reporte.py`, genotipos: la cigosidad se lee por índice de alelo (`0/2` → ALT 1 ausente, ALT 2 heterocigota; `1/2` → las dos heterocigotas). Los alelos con 0 copias (`0/0`, el otro ALT de un `0/2`) se descartan y se cuentan en el resumen. Si falta QUAL o DP → "sin datos de calidad" → No evaluable.
- [x] `reporte.py`, indels: recorta REF/ALT a la forma mínima (arregla las multialélicas separadas, p. ej. `CT>CTT` → `C>CT`). El requisito `bcftools norm -m -any -f GRCh38.fa` está en el docstring; correr a la izquierda en homopolímeros sigue dependiendo de Bioinformática.
- [x] Verificado con `paciente_prueba.vcf` (mismo resultado que antes) y con un VCF de 5 casos límite.
- [x] Pruebas automáticas en `pruebas/` (pytest en `environment.yml`): 77 pruebas, todas pasan. Contra el `reporte.py` anterior a la corrección fallan 27 (comprobado).
- [x] App principal con menú (`interfaz/app.py`) y página del reporte (`interfaz/ver_reporte.py`). `st.components.v1.html` → `st.iframe` en `ver_variantes.py` y `ver_estructura.py`. Las 5 páginas probadas con `streamlit.testing.v1.AppTest` (sin errores); visor 3D revisado a mano en el navegador.
- [x] Regla de "conservada" y su uso en la prioridad (ver "Conservación" en Biología). Columna `conservada` en `variantes_conocidas.csv`; conservación en las fichas del reporte (`.md` y `ver_reporte.py`) y en `ver_variantes.py`. 94 pruebas (17 nuevas).
- [x] *(Commit `50122d4`.)* Archivos nuevos de Bioinformática en `Proyecto_Bioinfo/` (ver "Avance del 5 de diciembre" en Trabajo de las compañeras).
- [x] Región de *splicing*: `consecuencia_intronica()` en `variantes_conocidas.py` y prioridad Media en `reporte.py`. Cambian 23 variantes (22 `intronica` → `region_splicing`, 1 → `splicing`), entre ellas las 2 patogénicas que la validación ciega dejaba en Baja. 106 pruebas, con la validación ciega incluida.
- [x] Enfermedad del gen e interpretación por herencia en el reporte (`.md`, `.csv`, consola y `ver_reporte.py`): ficha con enfermedad, OMIM y herencia, nota de herencia en las variantes Alta y tabla "Interpretación por gen". Tabla en `datos/enfermedades/`. 116 pruebas.
- [x] README reescrito: qué hace cada script, resultados principales, uso completo (análisis, interfaz, pruebas), pendientes y referencias (ClinVar, UniProt, MAFFT). Al cambiar algo visible, mantenerlo al día.

**Programación**
- [x] VEP por API REST (`analisis/vep.py`, `--vep`, casilla en la interfaz), comprobación de la REF contra GRCh38, BA1 con gnomAD, `anotar_proteina()` extraída de `variantes_conocidas.main()` (CSV idéntico, comprobado con `cmp`), `paciente_variantes_nuevas.vcf`. 130 pruebas, sin internet.
- [x] *(6 de diciembre.)* REF comprobada sin internet con la secuencia de GRCh38 guardada (`referencia.py`).
- [x] *(6 de diciembre.)* Reporte del mapeo con la cobertura de mosdepth (`cobertura.py`, `--cobertura`, carga en la interfaz, ejemplo simulado). 264 pruebas.
- [ ] Cobertura: separar exones codificantes de los de solo UTR (hoy cuentan todos) y, cuando haya un BAM real, agregar las estadísticas del mapeo (lecturas mapeadas, N50, calidad) de NanoPlot/`samtools stats`.
- [ ] VEP local (ensembl-vep + caché GRCh38) para pacientes reales; `leer_respuesta_vep()` ya lee su JSON.
- [x] *(6 de diciembre.)* Splicing por coordenadas con los exones MANE de Bioinformática (`ubicar_en_transcrito()`): bases del exón junto al borde (nota), deleción de 17 pb → splicing, `upstream`/`downstream`, prioridad por ubicación sin VEP. 247 pruebas (`test_splicing_mane.py`).
- [x] *(6 de diciembre.)* Fase de las variantes desde el VCF (`GT` con `|` y `PS`): cis/trans en `interpretar_gen`, línea "Fase" en las fichas, `paciente_fase.vcf`. 298 pruebas (`test_fase.py`).
- [x] *(6 de diciembre.)* Interfaz en **una sola página con pestañas** (Santiago no quería 5 páginas aparte): cada `ver_*.py` es una función `mostrar()` (y sigue abriendo sola con `if __name__ == "__main__"`), `st.stop()` → `return` (un `st.stop()` detendría también las otras pestañas), cada widget con `key` propia, filtros de variantes en un desplegable en vez de la barra lateral. `COLORES`, `CARRILES` y `nombre_region` juntos en `interfaz/comun.py`.
- [x] *(6 de diciembre.)* `pruebas/test_interfaz.py` con `AppTest` (8 pruebas; comprobado que fallan si se rompe una sección). 138 pruebas en total.
- [x] *(6 de diciembre.)* BLOSUM62, Grantham y `cons_similares` en `variantes_conocidas.csv` (columnas de antes y VCF idénticos, comprobado), en las fichas del reporte (`linea_cambio()`), en `ver_reporte.py` y en `ver_variantes.py`. 158 pruebas.
- [ ] Rango de genes en `reporte.py`: hoy se aproxima con las posiciones de ClinVar. Los exones MANE ya están; falta decidir cuánto promotor incluir (las 9 `upstream` de ClinVar llegan a 381 pb antes del exón 1).
- [x] *(6 de diciembre.)* Capa de riesgo, fase 1: Random Forest de patogenicidad (`modelo_patogenicidad.py`, `scikit-learn` y `matplotlib-base` en `environment.yml`), columna `prob_rf` en `variantes_conocidas.csv` (columnas de antes idénticas, comprobado) y en las fichas. 164 pruebas.
- [x] *(6 de diciembre.)* Capa de riesgo, fase 1b: región de UniProt en el Random Forest (ROC-AUC 0.762 → 0.792), `descargar`/`entrenar`, `probabilidad_cd3.csv` en vez de `probabilidad_por_cambio.csv`, sin "región desordenada". 170 pruebas.
- [ ] Random Forest: probar el pLDDT de AlphaFold como medida de desorden (coherente en todas las proteínas) y conservación precalculada (phyloP).
- [x] *(6 de diciembre.)* Capa de riesgo, fase 2: marco bayesiano de ACMG (`bayes_acmg.py`, `calibracion_rf.csv`), columnas `evidencia_acmg`, `prob_posterior` y `clase_acmg` en `variantes_conocidas.csv`, en las fichas del reporte y en la interfaz. Corregido además `consecuencia()`: `p.Ter165Tyr` (CD247) salía como nonsense y es pérdida del stop. 206 pruebas.
- [ ] Bayes: decidir si la clase ACMG reemplaza o complementa la prioridad por reglas; graduar PVS1 en el splicing ±1/±2 (exón que se salta, marco de lectura).
- [x] *(6 de diciembre.)* PVS1 según el NMD (último exón o últimos 50 nt del penúltimo) con los exones MANE. 277 pruebas (`test_nmd.py`).
- [x] *(6 de diciembre.)* Capa de riesgo, fase 3 (demográfica): `poblaciones.py` con gnomAD v4, portadores y afectados por gen y población, riesgo familiar con `--poblacion` y selector en el reporte, pestaña **Poblaciones**, PM2_apoyo y BA1 por población en `bayes_acmg.py`, columnas de gnomAD en `variantes_conocidas.csv`. 222 pruebas.
- [ ] Fase 3: confirmar con el profesor qué entiende por "demográfico" (¿basta portadores por población o quiere SNP de riesgo de CD247 del GWAS Catalog?).
- [ ] Fase 3: revisar si CD3G p.Lys71fs y p.Trp72fs son artefactos (homopolímero) y si conviene excluirlos de q.
- [ ] Borrar `datos/clinvar/clinvar_CD3E.tsv` (ya no se usa).

**Integración de `Proyecto_Bioinfo/`** (decidido en la auditoría)
- [x] `analisis/conservacion.py` y ortólogos canónicos en `datos/ortologos/` (hecho el 30 de noviembre; ver arriba).
- [x] Similitud además de identidad: `cons_similares` con BLOSUM62 > 0 (6 de diciembre). Falta decidir si se usa en la regla de `conservada`.
- [ ] Columna `posicion_en_ITAM` (antes de Y1 / entre Y1 y Y2 / después de Y2), idea de `analizar_motivo_ITAM.py`, y resumen tipo `analizar_cruce.py` con `pd.crosstab`.
- [ ] No integrar: `anotar_regiones.py` y `mapear_posicion_ITAM.py` (repiten `regiones.csv`; la columna `Inmediatamente_despues_de_Y` es Y+1 y es el origen del error del informe), `analizar_cambios_aa.py`, `datos/*.txt` (ya los reproduce `variantes_conocidas.py`).
- [ ] Borrar el `.py.save` y las 2 copias de `variant_summary` (unos 870 MB).
- [ ] Bitácoras (a cargo de las compañeras): el informe de VUS ya puede llenar su sección 8 con los scripts; corregir "inmediatamente después de Y" (es Y+3); en "Inicio de Proyecto" completar "[versión]" de BLAST y reescribir las frases en segunda persona copiadas del chat. Falta el script que une conservación y regiones (`VUS_missense_conservacion_regiones_GRCh38_CD3.txt`) y los comandos de ClinVar, ortólogos y MAFFT.

**Datos**
- [x] Transcritos MANE Select confirmados por Bioinformática (Ensembl REST, 6 de diciembre).
- [ ] ClinVar usa además `NM_000732.4` y `NM_000733.3` en 5 variantes de UTR (su numeración `c.` puede diferir de la versión actual).
- [ ] `sitios_importantes.csv` (puentes disulfuro, glicosilaciones, fosfositios curados en UniProt).
- [ ] Confirmar qué son los *Modified residue* de CD247 en UniProt.

**Bioinformática**
- [x] *(6 de diciembre.)* BED (y TSV) de exones MANE de los 4 genes.
- [ ] Arreglos pendientes de María José, sin cambios: `variantes_VUS_GRCh38.tsv`, `comparacion_tres_clases_variantes.tsv` y `fenotipos_por_variante.tsv` (los necesita `consolidar_entrega_bioinformatica.py`), y la línea `PY` suelta al final de `mapear_variantes_regiones.py`.
- [ ] Nuevo, para avisarles: `clasificar_splicing_mane_1.py` marca aceptor antes del exón 1 y donador después del último (CD3E c.-112G>A).
- [ ] Datos públicos de Nanopore de humano (genoma). Candidato para validar: HG002 de Genome in a Bottle.
- [ ] Pipeline: NanoPlot/chopper → minimap2 → samtools (BED) → Clair3 o bcftools → VCF; cobertura con `mosdepth --by exones_MANE_GRCh38.bed --thresholds 10,20,30` (`reporte.py --cobertura` ya la lee) y justificar los umbrales 10× / 95 %.
- [ ] Documentar los filtros del llamado de variantes.
- [ ] Unificar los ambientes `tcrcd3` y `bioinfo` en `environment.yml` (`mafft` ya está; fijar versiones).
- [ ] Entregar el VCF normalizado (`bcftools norm -m -any -f GRCh38.fa`; `reporte.py` lo exige) y justificar los filtros QUAL/DP para Nanopore (hoy QUAL ≥ 20 y DP ≥ 10 sin justificación; los errores típicos de Nanopore son indels en homopolímeros).

**Por definir**
- [ ] Confirmar con el profesor que el repositorio puede ser público.

## Cómo trabajar en este repositorio

- Antes de cambiar algo grande, explica el plan. Muestra los cambios antes de aplicarlos.
- Después de cambiar un script, **córrelo** y verifica el resultado con los datos reales.
- Commits pequeños, con mensaje en español que diga qué cambió. Haz commit solo cuando Santiago lo pida.
- Al terminar cada sesión, actualiza la sección **Pendientes** de este archivo.
