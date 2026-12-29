import sys
import fitz
import numpy as np

path = sys.argv[1]
doc = fitz.open(path)
pg = doc[0]

# 1. drawing order: index of dashed vline vs label fill rects
order = []
for i, d in enumerate(pg.get_drawings()):
    dash = d.get('dashes')
    fill = d.get('fill')
    col = d.get('color')
    if d.get('type') in ('s',) and dash and dash not in ('[] 0', None):
        order.append((i, 'dashed', tuple(round(c, 2) for c in (col or ())) ))
    if fill is not None and tuple(round(c, 3) for c in fill) == (1.0, 1.0, 1.0):
        order.append((i, 'white-fill', None))
for o in order[:20]:
    print(o)

# 2. pixel check: count ochre pixels inside the PTK2B label box
spans = []
for b in pg.get_text('dict')['blocks']:
    if b['type'] != 0:
        continue
    for l in b['lines']:
        for s in l['spans']:
            if s['text'].strip() in ('PTK2B', 'IKZF1', 'CD84', 'TAGAP', 'SLAMF1', 'DSTN'):
                spans.append((s['text'].strip(), fitz.Rect(s['bbox'])))
seen = {}
for name, r in spans:
    seen.setdefault(name, r)
for name, r in seen.items():
    rr = fitz.Rect(r.x0 - 1, r.y0 - 1, r.x1 + 1, r.y1 + 1)
    pix = pg.get_pixmap(clip=rr, matrix=fitz.Matrix(8, 8))
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    rgb = arr[:, :, :3].astype(int)
    ochre = (abs(rgb[:, :, 0] - 168) < 30) & (abs(rgb[:, :, 1] - 131) < 30) & (abs(rgb[:, :, 2] - 47) < 40)
    grey = (abs(rgb[:, :, 0] - 111) < 25) & (abs(rgb[:, :, 1] - 122) < 25) & (abs(rgb[:, :, 2] - 115) < 25)
    print(name, 'ochre px:', int(ochre.sum()), 'ref-grey px:', int(grey.sum()), 'of', rgb.shape[0] * rgb.shape[1])
