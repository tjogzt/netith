import sys
import fitz
import numpy as np

doc = fitz.open(sys.argv[1])
pg = doc[0]
names = ('PTK2B', 'IKZF1', 'CD84', 'TAGAP', 'SLAMF1', 'DSTN')
boxes = {}
for b in pg.get_text('dict')['blocks']:
    if b['type'] != 0:
        continue
    for l in b['lines']:
        for s in l['spans']:
            t = s['text'].strip()
            if t in names and t not in boxes:
                boxes[t] = fitz.Rect(s['bbox'])
for n, r in boxes.items():
    pix = pg.get_pixmap(clip=r, matrix=fitz.Matrix(10, 10))
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    rgb = arr[:, :, :3].astype(int)
    ochre = (abs(rgb[:, :, 0] - 168) < 40) & (abs(rgb[:, :, 1] - 131) < 40) & (abs(rgb[:, :, 2] - 47) < 50)
    grey = (abs(rgb[:, :, 0] - 111) < 20) & (abs(rgb[:, :, 1] - 122) < 20) & (abs(rgb[:, :, 2] - 115) < 20)
    print('%-8s ochre=%4d greyref=%4d  (inside text bbox)' % (n, ochre.sum(), grey.sum()))
