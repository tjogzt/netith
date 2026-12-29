import sys
import fitz
import numpy as np
from collections import Counter

doc = fitz.open(sys.argv[1])
pg = doc[0]
# sample colours across panel B bars region
clip = fitz.Rect(380, 40, 470, 100)
pix = pg.get_pixmap(clip=clip, matrix=fitz.Matrix(6, 6))
arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
rgb = arr[:, :, :3].reshape(-1, 3)
c = Counter(map(tuple, rgb))
for col, n in c.most_common(12):
    print(col, n)
