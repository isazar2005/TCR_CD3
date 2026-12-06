"""
Conservación evolutiva de cada posición de las proteínas CD3.

Para cada aminoácido de la proteína humana cuenta en cuántas especies hay el mismo
aminoácido, cuántas tienen otro y en cuántas cae un hueco del alineamiento.
Un hueco NO se cuenta como "no conservado": esa especie simplemente no se puede
comparar en esa posición.

Especies: las de datos/ortologos/ortologos.csv (tabla curada a mano, con la
accesión de UniProt de cada ortólogo y por qué se eligió).

Decisión sobre CD3γ/δ: en aves, anfibios y peces CD3γ y CD3δ son un solo gen
(CD3γ/δ), que en mamíferos se duplicó. Esa misma proteína se alinea con CD3D y
con CD3G, y por eso la conservación se da en dos niveles:
  - mamíferos: ratón, rata y vaca (ortólogos 1 a 1 de cada gen humano)
  - vertebrados: los mamíferos más pollo, rana (X. tropicalis) y fugu

Pasos (desde la carpeta principal del proyecto):
  python analisis/conservacion.py descargar   # UniProt → datos/ortologos/<gen>_ortologos.fasta
  python analisis/conservacion.py alinear     # MAFFT → <gen>_alineamiento.fasta y conservacion_por_posicion.csv

"descargar" necesita internet; "alinear" no (usa los FASTA ya guardados) y
necesita MAFFT instalado (está en environment.yml).
"""

import subprocess
import sys
from datetime import date
from pathlib import Path

import pandas as pd
import requests

# ---------------------------------------------------------------------------
# Rutas y parámetros
# ---------------------------------------------------------------------------
ORTOLOGOS = Path("datos/ortologos")
TABLA_ORTOLOGOS = ORTOLOGOS / "ortologos.csv"
REFERENCIAS = Path("datos/referencias")
REGIONES = Path("datos/regiones_funcionales/regiones.csv")

GENES = ["CD3D", "CD3E", "CD3G", "CD247"]
TAXON_HUMANO = 9606
URL_UNIPROT = "https://rest.uniprot.org/uniprotkb/{accesion}.json"

# L-INS-i: el método más preciso de MAFFT para pocas secuencias (< 200)
OPCIONES_MAFFT = ["--localpair", "--maxiterate", "1000", "--amino", "--quiet"]

# Zonas donde el alineamiento no es confiable (revisadas a mano). Ahí la conservación
# se calcula igual, pero la columna nota_alineamiento avisa que no hay que creerle mucho.
#   CD3E 24-33: el humano tiene una inserción respecto al ratón y las tres entradas de
#   rata en UniProt no coinciden entre sí (D4A5M2 contra la RefSeq NP_001101610.2, 8 aa más).
ZONAS_POCO_CONFIABLES = {
    "CD3E": [(24, 33, "alineamiento poco confiable: inserción humana y rata con secuencias predichas discordantes")],
}


def nota_alineamiento(gen, posicion):
    """El aviso de ZONAS_POCO_CONFIABLES para esa posición, o texto vacío."""
    for inicio, fin, nota in ZONAS_POCO_CONFIABLES.get(gen, []):
        if inicio <= posicion <= fin:
            return nota
    return ""


# ---------------------------------------------------------------------------
# Lectura y escritura de FASTA
# ---------------------------------------------------------------------------
def leer_fasta(ruta):
    """Diccionario {encabezado sin '>': secuencia}, en el orden del archivo."""
    secuencias = {}
    nombre = None
    for linea in Path(ruta).read_text().splitlines():
        linea = linea.strip()
        if linea.startswith(">"):
            nombre = linea[1:]
            secuencias[nombre] = ""
        elif nombre is not None:
            secuencias[nombre] += linea
    return secuencias


def escribir_fasta(secuencias, ruta):
    """Escribe {encabezado: secuencia} con líneas de 60 caracteres."""
    with open(ruta, "w") as archivo:
        for nombre, secuencia in secuencias.items():
            archivo.write(f">{nombre}\n")
            for inicio in range(0, len(secuencia), 60):
                archivo.write(secuencia[inicio:inicio + 60] + "\n")


def secuencia_humana(gen):
    """La proteína humana canónica de datos/referencias (la misma que usa variantes_conocidas.py)."""
    secuencias = leer_fasta(REFERENCIAS / f"{gen}_proteina.fasta")
    if len(secuencias) != 1:
        sys.exit(f"Error: {gen}_proteina.fasta debe tener una sola secuencia")
    return next(iter(secuencias.values()))


# ---------------------------------------------------------------------------
# 1. Descargar los ortólogos de UniProt y verificarlos
# ---------------------------------------------------------------------------
def nombres_de_gen(entrada):
    """Todos los nombres de gen de una entrada de UniProt (nombre principal y sinónimos)."""
    nombres = []
    for gen in entrada.get("genes", []):
        if "geneName" in gen:
            nombres.append(gen["geneName"]["value"])
        for clave in ("synonyms", "orfNames", "orderedLocusNames"):
            nombres += [s["value"] for s in gen.get(clave, [])]
    return nombres


def verificar_entrada(fila, entrada):
    """
    Lista de problemas de una entrada descargada comparada con lo que dice ortologos.csv:
    taxón, nombre del gen, longitud y si está revisada (Swiss-Prot).
    """
    problemas = []
    if "Inactive" in entrada.get("entryType", ""):
        return [f"{fila['accesion']} ya no existe en UniProt (entrada inactiva)"]

    taxon = entrada["organism"]["taxonId"]
    if taxon != fila["taxon"]:
        problemas.append(f"taxón {taxon}, se esperaba {fila['taxon']} ({fila['especie']})")

    nombres = nombres_de_gen(entrada)
    if fila["gen_uniprot"].lower() not in [n.lower() for n in nombres]:
        problemas.append(f"gen {nombres}, se esperaba {fila['gen_uniprot']}")

    longitud = entrada["sequence"]["length"]
    if longitud != fila["longitud"]:
        problemas.append(f"longitud {longitud}, se esperaba {fila['longitud']}")

    revisada = "Swiss-Prot" in entrada["entryType"]
    if revisada != (fila["revisada"] == "si"):
        problemas.append(f"revisada={revisada}, la tabla dice {fila['revisada']}")
    return problemas


def descargar(ortologos):
    """Descarga cada accesión, la verifica y escribe un FASTA por gen (humano primero)."""
    ORTOLOGOS.mkdir(parents=True, exist_ok=True)
    regiones = pd.read_csv(REGIONES)
    uniprot_humano = regiones.groupby("gen")["uniprot"].first()

    descargadas = {}     # accesión → entrada (CD3γ/δ se usa dos veces; se baja una sola)
    version_uniprot = ""
    registro = []
    errores = []

    for gen in GENES:
        secuencias = {f"Hs|{gen}|{uniprot_humano[gen]}": secuencia_humana(gen)}

        for _, fila in ortologos[ortologos["gen"] == gen].iterrows():
            accesion = fila["accesion"]
            if accesion not in descargadas:
                respuesta = requests.get(URL_UNIPROT.format(accesion=accesion), timeout=60)
                respuesta.raise_for_status()
                descargadas[accesion] = respuesta.json()
                version_uniprot = respuesta.headers.get("X-UniProt-Release", "desconocida")
            entrada = descargadas[accesion]

            problemas = verificar_entrada(fila, entrada)
            if problemas:
                errores.append(f"{gen} {fila['especie']} {accesion}: " + "; ".join(problemas))
                continue

            version_secuencia = entrada["entryAudit"]["sequenceVersion"]
            secuencias[f"{fila['abreviatura']}|{fila['gen_uniprot']}|{accesion}"] = entrada["sequence"]["value"]
            registro.append(f"{gen}\t{fila['especie']}\t{accesion}\tversión de secuencia {version_secuencia}")

        escribir_fasta(secuencias, ORTOLOGOS / f"{gen}_ortologos.fasta")
        print(f"{gen}: {len(secuencias)} secuencias → {ORTOLOGOS / f'{gen}_ortologos.fasta'}")

    if errores:
        print("\nEntradas que NO coinciden con ortologos.csv (no se usaron):")
        for error in errores:
            print("  " + error)
        sys.exit(1)

    with open(ORTOLOGOS / "registro_descarga.txt", "w") as archivo:
        archivo.write(f"Fecha: {date.today()}\n")
        archivo.write(f"UniProt release: {version_uniprot}\n")
        archivo.write(f"URL: {URL_UNIPROT}\n\n")
        archivo.write("\n".join(registro) + "\n")
    print(f"\nUniProt release {version_uniprot}; {len(descargadas)} entradas verificadas "
          f"(taxón, gen, longitud y revisión)")


# ---------------------------------------------------------------------------
# 2. Alinear con MAFFT
# ---------------------------------------------------------------------------
def version_mafft():
    """MAFFT escribe su versión en stderr, por ejemplo 'v7.526 (2024/Apr/26)'."""
    resultado = subprocess.run(["mafft", "--version"], capture_output=True, text=True)
    return resultado.stderr.strip()


def alinear_gen(entrada, salida):
    """Corre MAFFT sobre un FASTA y guarda el alineamiento. Devuelve el comando usado."""
    comando = ["mafft"] + OPCIONES_MAFFT + [str(entrada)]
    resultado = subprocess.run(comando, capture_output=True, text=True, check=True)
    Path(salida).write_text(resultado.stdout)
    return " ".join(comando) + f" > {salida}"


def verificar_humano(alineamiento, gen):
    """
    La fila humana del alineamiento, sin huecos, debe ser idéntica a
    datos/referencias/<gen>_proteina.fasta. Si no, la numeración no serviría.
    """
    humano = [s for nombre, s in alineamiento.items() if nombre.startswith("Hs|")]
    if len(humano) != 1:
        sys.exit(f"Error: el alineamiento de {gen} debe tener exactamente una secuencia humana")
    if humano[0].replace("-", "") != secuencia_humana(gen):
        sys.exit(f"Error: la secuencia humana del alineamiento de {gen} no es la de datos/referencias")
    return humano[0]


# ---------------------------------------------------------------------------
# 3. Conservación por posición
# ---------------------------------------------------------------------------
def columnas_humanas(fila_humana):
    """
    Lista donde el elemento i es la columna del alineamiento de la posición i+1 de
    la proteína humana (se cuentan solo los aminoácidos, no los huecos).
    """
    return [columna for columna, aa in enumerate(fila_humana) if aa != "-"]


def conservacion_gen(gen, alineamiento, ortologos_gen):
    """Tabla con una fila por posición de la proteína humana."""
    fila_humana = verificar_humano(alineamiento, gen)

    # abreviatura (Mm, Rn, ...) → secuencia alineada, en el orden de ortologos.csv
    por_abreviatura = {nombre.split("|")[0]: s for nombre, s in alineamiento.items()}
    especies = [(f["abreviatura"], f["grupo"]) for _, f in ortologos_gen.iterrows()]

    filas = []
    for posicion, columna in enumerate(columnas_humanas(fila_humana), start=1):
        aa_humano = fila_humana[columna]
        conteo = {"iguales": 0, "distintos": 0, "huecos": 0,
                  "iguales_mamiferos": 0, "comparables_mamiferos": 0}
        texto = []

        for abreviatura, grupo in especies:
            aa = por_abreviatura[abreviatura][columna]
            texto.append(f"{abreviatura}:{aa}")
            if aa == "-":
                conteo["huecos"] += 1
                continue
            igual = aa == aa_humano
            conteo["iguales" if igual else "distintos"] += 1
            if grupo == "mamifero":
                conteo["comparables_mamiferos"] += 1
                conteo["iguales_mamiferos"] += igual

        comparables = conteo["iguales"] + conteo["distintos"]
        filas.append({
            "gen": gen,
            "posicion_proteina": posicion,
            "aa_humano": aa_humano,
            "aa_ortologos": " ".join(texto),
            "cons_iguales": conteo["iguales"],
            "cons_comparables": comparables,
            "cons_huecos": conteo["huecos"],
            "cons_iguales_mamiferos": conteo["iguales_mamiferos"],
            "cons_comparables_mamiferos": conteo["comparables_mamiferos"],
            # Fracción de especies comparables con el mismo aminoácido (vacía si no hay ninguna)
            "conservacion": round(conteo["iguales"] / comparables, 2) if comparables else None,
            "nota_alineamiento": nota_alineamiento(gen, posicion),
        })
    return pd.DataFrame(filas)


def alinear(ortologos, carpeta=ORTOLOGOS):
    """Alinea los 4 genes, verifica la fila humana y escribe la conservación por posición."""
    version = version_mafft()
    if not version:
        sys.exit("Error: no se encontró MAFFT (conda install -c bioconda mafft)")

    comandos = []
    tablas = []
    for gen in GENES:
        entrada = carpeta / f"{gen}_ortologos.fasta"
        salida = carpeta / f"{gen}_alineamiento.fasta"
        comandos.append(alinear_gen(entrada, salida))
        tablas.append(conservacion_gen(gen, leer_fasta(salida), ortologos[ortologos["gen"] == gen]))
        print(f"{gen}: alineado y fila humana idéntica a datos/referencias")

    tabla = pd.concat(tablas, ignore_index=True)
    tabla.to_csv(carpeta / "conservacion_por_posicion.csv", index=False)

    with open(carpeta / "registro_alineamiento.txt", "w") as archivo:
        archivo.write(f"Fecha: {date.today()}\n")
        archivo.write(f"MAFFT: {version}\n\n")
        archivo.write("\n".join(comandos) + "\n")

    print(f"\nMAFFT {version}; {len(tabla)} posiciones → {carpeta / 'conservacion_por_posicion.csv'}")
    return tabla


# ---------------------------------------------------------------------------
# Programa principal
# ---------------------------------------------------------------------------
def main():
    pasos = {"descargar": descargar, "alinear": alinear}
    if len(sys.argv) != 2 or sys.argv[1] not in pasos:
        sys.exit("Uso: python analisis/conservacion.py descargar|alinear")
    ortologos = pd.read_csv(TABLA_ORTOLOGOS)
    pasos[sys.argv[1]](ortologos)


if __name__ == "__main__":
    main()
