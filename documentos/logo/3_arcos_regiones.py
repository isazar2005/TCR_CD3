"""Variante: los arcos azul y salvia pintados con los colores de las regiones de CD3ε
(de arriba hacia abajo: péptido señal, extracelular, transmembrana, citoplasmático, ITAM)."""
import sys
import numpy as np
from PIL import Image

im = Image.open(sys.argv[1]).convert("RGBA")
a = np.array(im).astype(float)
rgb = a[..., :3]
h, w, _ = a.shape
cx, cy = 511.5, 510.5
yy, xx = np.mgrid[0:h, 0:w]
d = np.hypot(xx - cx, yy - cy)
CREMA = np.array([251, 247, 240.])
r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
banda = (d > 413) & (d < 438)
# Ángulo desde arriba (0) hasta abajo (π), igual para los dos lados
ang = np.arccos(np.clip((cy - yy) / np.maximum(d, 1), -1, 1))
# Los arcos van de 26° a 153°; fuera de eso están las hojitas (se dejan como están)
lo, hi = np.radians(26), np.radians(153)
frio = banda & (g + b > 2 * r - 10) & (ang >= lo) & (ang <= hi)   # azul o salvia
t = (ang - lo) / (hi - lo)                    # 0 = extremo de arriba, 1 = de abajo
# CD3ε (207 aa): péptido señal 1–22, extracelular 23–126, TM 127–152, cito 153–177, ITAM 178–207
cortes = [(22, "#9e9e9e"), (126, "#4c9be8"), (152, "#f2b134"), (177, "#7cc47f"), (207, "#d64545")]
def color(aa):
    for fin, c in cortes:
        if aa <= fin:
            return np.array([int(c[i:i + 2], 16) for i in (1, 3, 5)], float)
    return color(207)
aa = 1 + t * 206
ref = np.array([140, 160, 160.])                  # color típico de los arcos
peso = np.clip(np.linalg.norm(rgb - CREMA, axis=2) / np.linalg.norm(ref - CREMA), 0, 1)
for y, x in zip(*np.nonzero(frio)):
    nuevo = color(aa[y, x])
    a[y, x, :3] = CREMA + (nuevo - CREMA) * peso[y, x]
Image.fromarray(a.astype(np.uint8), "RGBA").save(sys.argv[2])
print(f"arcos: {frio.sum()} px, de {np.degrees(lo):.0f}° a {np.degrees(hi):.0f}°")
