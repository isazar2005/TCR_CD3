"""Logo 'bioinformático' y minimalista: sin hojas, estrella ni huellas, con la etiqueta >NaTe en JetBrains Mono."""
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

ENTRADA, SALIDA = sys.argv[1], sys.argv[2]
CREMA = (251, 247, 240)
TERRA, CAFE = (192, 106, 82, 255), (60, 40, 36, 255)
S = 4

im = Image.open(ENTRADA).convert("RGBA")
a = np.array(im).astype(int)
r, g, b = a[..., 0], a[..., 1], a[..., 2]

# 1. Borrar las hojas y los puntitos (verdes) y la estrella (terracota)
def borrar(x0, y0, x1, y1, mascara):
    zona = np.zeros(r.shape, bool); zona[y0:y1, x0:x1] = True
    sel = zona & mascara
    a[sel, :3] = CREMA

# Arriba: las hojas están entre el anillo y las huellas. Se borra todo lo que esté más
# cerca de la vertical que el final de los arcos (22°) o por dentro de los anillos
cx, cy0 = 511.5, 510.5
yy, xx = np.mgrid[0:r.shape[0], 0:r.shape[1]]
dist = np.hypot(xx - cx, yy - cy0)
ang = np.degrees(np.arccos(np.clip((cy0 - yy) / np.maximum(dist, 1), -1, 1)))
arriba = (dist < 448) & ((ang < 22.5) | (dist < 398) | ((ang < 25) & (dist > 418)))
for caja in [(310, 88, 404, 190), (620, 88, 716, 190)]:
    borrar(*caja, arriba)
# Abajo: las hojas tocan la pata del pug, así que solo se borra lo verde
verde = (g - r > 8) & (g > 110)
casi = (np.abs(g - r) < 40) & (r + g + b > 450)     # bordes suavizados claros
for caja in [(390, 912, 478, 975), (546, 912, 640, 975)]:
    borrar(*caja, verde)
    borrar(*caja, casi)
borrar(482, 918, 542, 978, np.ones(r.shape, bool))          # estrella
borrar(395, 55, 630, 155, dist < 449)                         # huellas (sin tocar el anillo)
im = Image.fromarray(a.astype(np.uint8), "RGBA")

capa = Image.new("RGBA", (im.width * S, im.height * S), (0, 0, 0, 0))
d = ImageDraw.Draw(capa)

def fuente(tam, peso):
    f = ImageFont.truetype(str(Path(__file__).parent / "fuentes" / "JetBrainsMono.ttf"), tam * S)
    f.set_variation_by_name(peso)
    return f

def centrado(texto, f, cx, cy, color):
    caja = d.textbbox((0, 0), texto, font=f, anchor="ls")
    d.text((cx - (caja[2] - caja[0]) / 2, cy - caja[1] / 2), texto, font=f, fill=color, anchor="ls")

# 2. Etiqueta >NaTe
caja = (326, 776, 698, 934)
d.rounded_rectangle([v * S for v in caja], radius=42 * S, fill=CREMA + (255,), outline=TERRA, width=5 * S)
f = fuente(112, b"ExtraBold")
ancho = d.textlength("N", font=f)
cx, cyl = (caja[0] + caja[2]) / 2 * S, (caja[1] + caja[3]) / 2 * S
for i, (letra, color) in enumerate(zip(">NaTe", [TERRA, CAFE, CAFE, CAFE, CAFE])):
    centrado(letra, f, cx - ancho * 2.5 + ancho * (i + 0.5), cyl, color)

im.alpha_composite(capa.resize(im.size, Image.LANCZOS))
im.save(SALIDA)
