# Logo de NaTe

NaTe viene de las mascotas de los dos integrantes (el pug y el gato del logo).

| Archivo | Qué es |
|---|---|
| `nate_logo_final.png` | **El que usa la app.** Arcos interiores en los colores de las regiones de CD3ε (péptido señal, extracelular, transmembrana, citoplasmático e ITAM), etiqueta `>NaTe` (como un encabezado FASTA) en JetBrains Mono, y fondo transparente salvo la etiqueta |
| `nate_icono.png` | Solo las caritas, para tamaños pequeños (pestaña del navegador, esquina de la app) |

Las versiones intermedias (el original con el fondo de cuadritos pintado, el fondo limpio,
los arcos y la versión con fondo) se borraron el 6 de diciembre: solo se guardan las que
usa la app. Los scripts quedan para documentar cómo se hizo; para volver a correrlos hace
falta el original.

La app usa copias de 512 px en `interfaz/imagenes/`.

Cómo se hicieron (desde esta carpeta, con Pillow, numpy y scipy; partiendo del original):

```bash
python 1_limpiar_fondo.py nate_logo_original.png nate_logo.png
python 2_icono.py nate_logo.png nate_icono.png 515 455 330     # centro x, centro y, radio del recorte
python 3_arcos_regiones.py nate_logo.png nate_logo_regiones.png
python 4_logo_bio.py nate_logo_regiones.png nate_logo_bio.png    # usa fuentes/JetBrainsMono.ttf
python 5_fondo_transparente.py nate_logo_bio.png nate_logo_final.png
```

JetBrains Mono es de Google Fonts (licencia SIL Open Font License, se puede redistribuir).

El paso 1 busca los píxeles grises claros sin color (los cuadritos) que están conectados
con el borde del anillo, los cambia por crema, y deja transparente todo lo que está
fuera del círculo.
