import sys
import fitz

doc = fitz.open(sys.argv[1])
pg = doc[0]
for i, d in enumerate(pg.get_drawings()):
    if i < 17000:
        continue
    dash = d.get('dashes')
    fill = d.get('fill')
    if (dash and dash not in ('[] 0', None)) or (fill is not None and tuple(round(c, 2) for c in fill) == (1.0, 1.0, 1.0)):
        r = d.get('rect')
        print(i, 'type', d.get('type'), 'dash', dash, 'fill', fill, 'color', d.get('color'),
              'rect', [round(v, 1) for v in (r.x0, r.y0, r.x1, r.y1)] if r else None)
