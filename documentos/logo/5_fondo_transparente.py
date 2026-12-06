"""Deja transparente el fondo crema del logo (menos la etiqueta >NaTe).
Los bordes suavizados de las líneas se 'des-mezclan' del crema para que no quede
un halo claro sobre fondos oscuros."""
import sys
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

CREMA = np.array([251, 247, 240.])
ETIQUETA = (326, 776, 698, 934)         # la misma caja de 4_logo_bio.py

im = Image.open(sys.argv[1]).convert("RGBA")
a = np.array(im).astype(float)
rgb, alfa = a[..., :3], a[..., 3] / 255

# La etiqueta (rectángulo redondeado) no se toca
etiqueta = Image.new("L", im.size, 0)
ImageDraw.Draw(etiqueta).rounded_rectangle(ETIQUETA, radius=42, fill=255)
etiqueta = np.array(etiqueta) > 0

# Fondo: crema (o casi) y fuera de la etiqueta
cerca = np.linalg.norm(rgb - CREMA, axis=2)
fondo = (cerca < 6) & ~etiqueta
# Solo las zonas grandes: dentro de los ojos hay brillos casi del mismo color
etiquetas, _ = ndimage.label(fondo)
tamanos = np.bincount(etiquetas.ravel())
grandes = np.nonzero(tamanos > 400)[0]
fondo = np.isin(etiquetas, grandes[grandes > 0])
# Unos huequitos (entre las cabezas, entre las caras, junto a una oreja y una pata) quedaron con restos grises de los
# cuadritos (no se conectaban con el resto del fondo): se agregan a mano
claro = ((rgb.max(2) - rgb.min(2)) < 16) & (rgb.mean(2) > 185) & ~etiqueta
etiquetas, _ = ndimage.label(claro)
for x, y in [(537, 355), (540, 567), (719, 875), (112, 392)]:
    if etiquetas[y, x]:
        fondo |= etiquetas == etiquetas[y, x]
# Borde: 2 píxeles alrededor del fondo, donde las líneas se mezclan con el crema
borde = ndimage.binary_dilation(fondo, iterations=2) & ~fondo & ~etiqueta

nuevo_alfa = alfa.copy()
nuevo_alfa[fondo] = 0
# Color-a-transparencia: el píxel = α·color + (1−α)·crema; se estima α y se despeja el color
UMBRAL = 90.0
a_borde = np.clip(cerca[borde] / UMBRAL, 0, 1)
a_borde = np.maximum(a_borde, 0.05)
color = (rgb[borde] - (1 - a_borde)[:, None] * CREMA) / a_borde[:, None]
rgb[borde] = np.clip(color, 0, 255)
nuevo_alfa[borde] = alfa[borde] * a_borde

salida = np.dstack([rgb, nuevo_alfa * 255]).astype(np.uint8)
Image.fromarray(salida, "RGBA").save(sys.argv[2])
print("transparentes:", fondo.sum(), "· bordes:", borde.sum())
