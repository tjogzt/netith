import sys
import fitz

path = sys.argv[1]
doc = fitz.open(path)
page = doc[0]
spans = []
for b in page.get_text('dict')['blocks']:
    if b['type'] != 0:
        continue
    for l in b['lines']:
        for s in l['spans']:
            spans.append(s)
segs = []
for d in page.get_drawings():
    if d.get('color') is None:
        continue
    for item in d.get('items', []):
        if item and item[0] == 'l':
            segs.append((item[1], item[2], d.get('color'), d.get('dashes'), d.get('width')))
seen = {}
for s in spans:
    t = s['text'].strip()
    if not t:
        continue
    r = fitz.Rect(s['bbox'])
    for (p, q, col, dash, w) in segs:
        n = 200
        for i in range(n + 1):
            tt = i / n
            x = p.x + (q.x - p.x) * tt
            y = p.y + (q.y - p.y) * tt
            if r.x0 < x < r.x1 and r.y0 < y < r.y1:
                seen.setdefault(t, []).append(((round(p.x), round(p.y)), (round(q.x), round(q.y)),
                                               tuple(round(c, 2) for c in col), dash, round(w or 0, 2)))
                break
for k, v in seen.items():
    print(k, v[:2])
