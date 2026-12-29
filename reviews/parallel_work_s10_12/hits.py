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
    for item in d.get('items', []):
        if item and item[0] == 'l':
            segs.append((item[1], item[2], d.get('color'), d.get('dashes'), d.get('width')))
seen = {}
for s in spans:
    t = s['text'].strip()
    if not t:
        continue
    r = fitz.Rect(s['bbox'])
    hits = 0
    for (p, q, col, dash, w) in segs:
        # proper segment-rect intersection test (coarse but fine here)
        if fitz.Rect(min(p.x, q.x) - 0.1, min(p.y, q.y) - 0.1, max(p.x, q.x) + 0.1, max(p.y, q.y) + 0.1).intersects(r):
            # check if not just corner touch: sample points along the segment
            n = 60
            inside = False
            for i in range(n + 1):
                tt = i / n
                x = p.x + (q.x - p.x) * tt
                y = p.y + (q.y - p.y) * tt
                if r.x0 < x < r.x1 and r.y0 < y < r.y1:
                    inside = True
                    break
            if inside:
                hits += 1
    if hits:
        seen.setdefault(t, [0, 0])
        seen[t][0] += 1
        seen[t][1] += 1
for k, v in sorted(seen.items(), key=lambda kv: -kv[1][0]):
    print('%-20s hits=%d' % (k, v[0]))
