import sys
import fitz
import numpy as np

doc = fitz.open(sys.argv[1])
pg = doc[0]
name = sys.argv[2]
r = None
for b in pg.get_text('dict')['blocks']:
    if b['type'] != 0:
        continue
    for l in b['lines']:
        for s in l['spans']:
            if s['text'].strip() == name:
                r = fitz.Rect(s['bbox'])
for pad in (0.0,):
    rr = fitz.Rect(r.x0 - 3, r.y0 - 3, r.x1 + 3, r.y1 + 3)
    pix = pg.get_pixmap(clip=rr, matrix=fitz.Matrix(8, 8))
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    rgb = arr[:, :, :3].astype(int)
    ochre = (abs(rgb[:, :, 0] - 168) < 40) & (abs(rgb[:, :, 1] - 131) < 40) & (abs(rgb[:, :, 2] - 47) < 50)
    ys, xs = np.where(ochre)
    vals = {}
    for y, x in zip(ys, xs):
        k = tuple(rgb[y, x])
        vals[k] = vals.get(k, 0) + 1
    print(name, 'bbox', [round(v, 1) for v in r], 'top colours', sorted(vals.items(), key=lambda kv: -kv[1])[:5])
