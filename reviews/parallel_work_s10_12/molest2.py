import sys
import fitz
import numpy as np

path = sys.argv[1]
doc = fitz.open(path)
pg = doc[0]
want = sys.argv[2] if len(sys.argv) > 2 else 'PTK2B'
r = None
for b in pg.get_text('dict')['blocks']:
    if b['type'] != 0:
        continue
    for l in b['lines']:
        for s in l['spans']:
            if s['text'].strip() == want:
                r = fitz.Rect(s['bbox'])
                break
print('bbox', r)
rr = fitz.Rect(r.x0 - 3, r.y0 - 3, r.x1 + 3, r.y1 + 3)
pix = pg.get_pixmap(clip=rr, matrix=fitz.Matrix(8, 8))
arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
rgb = arr[:, :, :3].astype(int)
ochre = (abs(rgb[:, :, 0] - 168) < 40) & (abs(rgb[:, :, 1] - 131) < 40) & (abs(rgb[:, :, 2] - 47) < 50)
ys, xs = np.where(ochre)
print('n', len(xs), 'x range', xs.min() if len(xs) else None, xs.max() if len(xs) else None,
      'y range', ys.min() if len(ys) else None, ys.max() if len(ys) else None)
cols = {}
for x in xs:
    cols[x] = cols.get(x, 0) + 1
print('top columns', sorted(cols.items(), key=lambda kv: -kv[1])[:10], 'width', rgb.shape[1])
