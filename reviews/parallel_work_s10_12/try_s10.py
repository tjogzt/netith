import re
import subprocess
import sys

src = open('/Volumes/Mac DS/subject10/code/R/figures/figS10_perturb_seq.R').read()

variants = {}

# variant 1: bigger repulsion padding, more force
v1 = src.replace(
    'box.padding = 0.30, point.padding = 0.25, min.segment.length = 0,',
    'box.padding = 0.50, point.padding = 0.50, force = 2, min.segment.length = 0,')
variants['v1'] = v1

# variant 2: v1 + y headroom
v2 = v1.replace(
    '  labs(title = "A  Virtual perturbation effect sizes",\n       x = "Cohen\'s d", y = "-log10(FDR)") +',
    '  scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +\n  labs(title = "A  Virtual perturbation effect sizes",\n       x = "Cohen\'s d", y = "\\u2212log10(FDR)") +')
variants['v2'] = v2

# variant 3: boxed labels (geom_label_repel style) via label.padding? keep text + white bg, nudge
v3 = v1.replace(
    '                  bg.colour = "white", bg.r = 0.10, max.overlaps = Inf, seed = SEED) +',
    '                  bg.colour = "white", bg.r = 0.15, max.overlaps = Inf, seed = SEED,\n                  direction = "both", max.iter = 20000, max.time = 2) +')
variants['v3'] = v3

name = sys.argv[1] if len(sys.argv) > 1 else 'v1'
code = variants[name].replace('NAME <- "FigS10_perturb_seq"', 'NAME <- "TRY_%s"' % name)
code = code.replace('save_panels(list(pA, pB, pC, pD), NAME)', '# no panel export')
path = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/try_s10_%s.R' % name
open(path, 'w').write(code)
r = subprocess.run(['Rscript', path], cwd='/Volumes/Mac DS/subject10', capture_output=True, text=True)
print(r.stdout[-800:])
print(r.stderr[-1500:])
