import glob
import os
import fitz

files = sorted(glob.glob('/Volumes/Mac DS/subject10/results/submission/figures/*.pdf'))
for f in files:
    doc = fitz.open(f)
    pg = doc[0]
    W, H = pg.rect.width, pg.rect.height
    minx, maxx, miny, maxy = 1e9, -1e9, 1e9, -1e9
    worst = None
    for b in pg.get_text('dict')['blocks']:
        if b['type'] != 0:
            continue
        for l in b['lines']:
            for s in l['spans']:
                if not s['text'].strip():
                    continue
                x0, y0, x1, y1 = s['bbox']
                if x1 > maxx:
                    maxx = x1
                    worst = s['text'][:40]
                minx = min(minx, x0)
                miny = min(miny, y0)
                maxy = max(maxy, y1)
    print('%-46s W=%5.1f H=%5.1f  left=%4.1f right=%5.1f top=%4.1f bottom=%5.1f  rightmost=%r'
          % (os.path.basename(f), W, H, minx, W - maxx, miny, H - maxy, worst))
