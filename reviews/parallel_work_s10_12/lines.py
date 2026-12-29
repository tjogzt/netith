import sys
import fitz

path = sys.argv[1]
doc = fitz.open(path)
pg = doc[0]
print('page', pg.rect)
segs = []
for d in pg.get_drawings():
    for it in d.get('items', []):
        if it and it[0] == 'l':
            p, q = it[1], it[2]
            L = abs(p.x - q.x) + abs(p.y - q.y)
            segs.append((L, p, q, d.get('color'), d.get('dashes'), d.get('width')))
segs.sort(key=lambda s: -s[0])
for L, p, q, c, dash, w in segs[:25]:
    print('L=%7.1f  (%6.1f,%6.1f)-(%6.1f,%6.1f) w=%.2f dash=%s col=%s' % (L, p.x, p.y, q.x, q.y, w or 0, dash, c))
