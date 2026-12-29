import re
import sys

md = open('/Volumes/Mac DS/subject10/results/submission/Supplementary_Information.md').read()
lines = md.split('\n')
caps = {}
for ln in lines:
    m = re.match(r'\*\*Supplementary Fig\. (\d+): (.*)', ln)
    if m:
        caps[int(m.group(1))] = ln.strip()

sys.path.insert(0, '/Users/taozhu/.hermes/skills/cns-figure-skill/scripts')
import cns_figure_kit as cns

for n in (10, 11, 12):
    p = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/cap_%d.md' % n
    open(p, 'w').write(caps[n])
    r = cns.check_legend_completeness(p)
    print(n, {k: v for k, v in r.items() if k != 'text'})
    print()
