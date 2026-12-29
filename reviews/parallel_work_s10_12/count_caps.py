import re
import sys
import json

md = open('/Volumes/Mac DS/subject10/results/submission/Supplementary_Information.md').read()
lines = md.split('\n')

caps = {}
for i, ln in enumerate(lines):
    m = re.match(r'\*\*Supplementary Fig\. (\d+): (.*)', ln)
    if m:
        caps[int(m.group(1))] = ln

for n in (10, 11, 12):
    c = caps[n]
    body = re.sub(r'\*\*', '', c)
    words = len(body.split())
    print(n, 'words:', words)
    print(c[:400])
    print('---')
