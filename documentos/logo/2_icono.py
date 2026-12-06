"""Ícono: las dos caritas en un círculo crema con el anillo terracota."""
import sys
import numpy as np
from PIL import Image, ImageDraw

logo = Image.open(sys.argv[1]).convert("RGBA")
cx, cy, r = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
TERRACOTA, CREMA = (192, 106, 82, 255), (251, 247, 240, 255)
lado = 2 * r
recorte = logo.crop((cx - r, cy - r, cx + r, cy + r))
grande = 4 * lado  # se dibuja grande y se reduce: bordes suaves
fondo = Image.new("RGBA", (lado, lado), (0, 0, 0, 0))
mascara = Image.new("L", (grande, grande), 0)
ImageDraw.Draw(mascara).ellipse((0, 0, grande - 1, grande - 1), fill=255)
mascara = mascara.resize((lado, lado), Image.LANCZOS)
base = Image.new("RGBA", (lado, lado), CREMA)
base.alpha_composite(recorte)
fondo.paste(base, (0, 0), mascara)
anillo = Image.new("RGBA", (grande, grande), (0, 0, 0, 0))
grosor = int(grande * 0.035)
ImageDraw.Draw(anillo).ellipse((grosor // 2, grosor // 2, grande - grosor // 2, grande - grosor // 2),
                               outline=TERRACOTA, width=grosor)
fondo.alpha_composite(anillo.resize((lado, lado), Image.LANCZOS))
fondo.resize((512, 512), Image.LANCZOS).save(sys.argv[2])
