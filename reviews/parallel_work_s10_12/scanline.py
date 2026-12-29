import sys
import fitz
import numpy as np

doc = fitz.open(sys.argv[1])
pg = doc[0]
for i, d in enumerate(pg.get_drawings()):
    if i < 17200 or i > 17225:
        continue
    print(i, d.get('type'), 'fill', d.get('fill'), 'fill_opacity', d.get('fill_opacity'),
          'stroke_opacity', d.get('stroke_opacity'), 'color', d.get('color'), 'width', d.get('width'),
          'layer', d.get('layer'), 'level', d.get('level'), 'seqno', d.get('seqno'))
print()
# pixel dump along one scan line through PTK2B
pg.get_pixmap(clip=fitz.Rect(96, 52, 104, 62), matrix=fitz.Matrix(16, 16)).save('/tmp/ptk2b_zoom.png')
img = fitz.Pixmap('/tmp/ptk2b_zoom.png')
w, h, n = img.width, img.height, img.n
s = img.samples
row = h // 2
pix = []
for x in range(0, w, 4):
    i = (row * w + x) * n
    pix.append(tuple(s[i:i + 3]))
print('scanline colours:', pix)
