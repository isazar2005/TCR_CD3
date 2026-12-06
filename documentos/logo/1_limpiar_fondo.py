"""Quita el fondo de cuadritos pintado: transparente fuera del anillo, crema adentro."""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage

CREMA = np.array([251, 247, 240])
src = Image.open(sys.argv[1]).convert("RGB")
a = np.array(src).astype(float)
h, w, _ = a.shape
cx, cy, r = 511.5, 510.5, 467.0
yy, xx = np.mgrid[0:h, 0:w]
d = np.hypot(xx - cx, yy - cy)

# Píxeles "de fondo": grises claros sin color (los cuadritos)
sat = a.max(2) - a.min(2)
val = a.mean(2)
fondo = (sat < 14) & (val > 185)
# Solo los conectados al borde del anillo (no los brillos de los ojos ni dientes)
etiquetas, n = ndimage.label(fondo)
semillas = fondo & (d > 380) & (d < r)
ids = np.unique(etiquetas[semillas]); ids = ids[ids > 0]
es_fondo = np.isin(etiquetas, ids)
# 1 px más para comerse el borde suavizado de los cuadritos
es_fondo = ndimage.binary_dilation(es_fondo, iterations=1) & (sat < 22) & (val > 160)

out = a.copy()
out[es_fondo] = CREMA
alfa = np.clip(r + 0.5 - d, 0, 1) * 255          # círculo con borde suave
# Fuera del anillo: transparente; el anillo exterior queda intacto
rgba = np.dstack([out, alfa]).astype(np.uint8)
Image.fromarray(rgba, "RGBA").save(sys.argv[2])
print("fondo reemplazado:", es_fondo.sum(), "px")
