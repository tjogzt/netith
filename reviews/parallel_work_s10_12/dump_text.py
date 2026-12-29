import sys
import fitz

path = sys.argv[1]
doc = fitz.open(path)
pg = doc[0]
seen = set()
rows = []
for b in pg.get_text('dict')['blocks']:
    if b['type'] != 0:
        continue
    for l in b['lines']:
        for s in l['spans']:
            t = s['text'].strip()
            if not t:
                continue
            key = (t, tuple(round(v, 1) for v in s['bbox']))
            if key in seen:
                continue
            seen.add(key)
            rows.append((round(s['bbox'][1], 1), round(s['bbox'][0], 1),
                         round(s['bbox'][3], 1), round(s['bbox'][2], 1),
                         round(s['size'], 2), s['font'], t))
rows.sort()
for r in rows:
    print("y%7.1f-%7.1f x%7.1f-%7.1f sz%5.2f %-22s %r" % (r[0], r[2], r[1], r[3], r[4], r[5][:22], r[6]))
