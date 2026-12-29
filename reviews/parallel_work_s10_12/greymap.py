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
                break
pix = pg.get_pixmap(clip=r, matrix=fitz.Matrix(10, 10))
arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
rgb = arr[:, :, :3].astype(int)
grey = (abs(rgb[:, :, 0] - 111) < 20) & (abs(rgb[:, :, 1] - 122) < 20) & (abs(rgb[:, :, 2] - 115) < 20)
ys, xs = np.where(grey)
print(name, r, 'n', len(xs))
if len(xs):
    print('x', xs.min(), xs.max(), 'y', ys.min(), ys.max(), 'img', rgb.shape)
    # print a coarse map
    H, W = grey.shape
    for yy in range(0, H, max(1, H // 20)):
        print(''.join('#' if grey[yy, xx] else '.' for xx in range(0, W, max(1, W // 60))))
