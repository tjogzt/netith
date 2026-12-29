import subprocess
import sys

src = open('/Volumes/Mac DS/subject10/code/R/figures/figS10_perturb_seq.R').read()

old = '''  geom_text_repel(data = labA, aes(x = cohens_d, y = neg_log_p, label = gene),
                  inherit.aes = FALSE, size = FONT_BASE / .pt, fontface = "italic",
                  family = "Arial", colour = COL_NETITH,
                  box.padding = 0.30, point.padding = 0.25, min.segment.length = 0,
                  segment.colour = COL_REF, segment.size = 0.25,
                  bg.colour = "white", bg.r = 0.10, max.overlaps = Inf, seed = SEED) +'''

new = '''  geom_label_repel(data = labA, aes(x = cohens_d, y = neg_log_p, label = gene),
                  inherit.aes = FALSE, size = FONT_BASE / .pt, fontface = "italic",
                  family = "Arial", colour = COL_NETITH,
                  fill = "white", label.size = 0, label.padding = unit(0.10, "lines"),
                  box.padding = 0.40, point.padding = 0.30, min.segment.length = 0,
                  segment.colour = COL_REF, segment.size = 0.25,
                  max.overlaps = Inf, seed = SEED) +'''

assert old in src
code = src.replace(old, new)
code = code.replace('NAME <- "FigS10_perturb_seq"', 'NAME <- "TRY_lbl"')
code = code.replace('save_panels(list(pA, pB, pC, pD), NAME)', '# no panel export')
path = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/try_s10_lbl.R'
open(path, 'w').write(code)
r = subprocess.run(['Rscript', path], cwd='/Volumes/Mac DS/subject10', capture_output=True, text=True)
print(r.stdout[-500:])
print(r.stderr[-800:])
