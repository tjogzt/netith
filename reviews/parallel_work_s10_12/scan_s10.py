import re
import subprocess
import sys
sys.path.insert(0, '/Users/taozhu/.hermes/skills/cns-figure-skill/scripts')
import cns_fig1_kit as f1

src = open('/Volumes/Mac DS/subject10/code/R/figures/figS10_perturb_seq.R').read()
old = '''  geom_text_repel(data = labA, aes(x = cohens_d, y = neg_log_p, label = gene),
                  inherit.aes = FALSE, size = FONT_BASE / .pt, fontface = "italic",
                  family = "Arial", colour = COL_NETITH,
                  box.padding = 0.30, point.padding = 0.25, min.segment.length = 0,
                  segment.colour = COL_REF, segment.size = 0.25,
                  bg.colour = "white", bg.r = 0.10, max.overlaps = Inf, seed = SEED) +'''

def build(seed, bp, pp):
    new = '''  geom_label_repel(data = labA, aes(x = cohens_d, y = neg_log_p, label = gene),
                  inherit.aes = FALSE, size = FONT_BASE / .pt, fontface = "italic",
                  family = "Arial", colour = COL_NETITH,
                  fill = "white", label.size = 0, label.padding = unit(0.10, "lines"),
                  box.padding = %s, point.padding = %s, min.segment.length = 0,
                  segment.colour = COL_REF, segment.size = 0.25,
                  max.overlaps = Inf, seed = %d) +''' % (bp, pp, seed)
    code = src.replace(old, new)
    code = code.replace('NAME <- "FigS10_perturb_seq"', 'NAME <- "TRY_scan"')
    code = code.replace('save_panels(list(pA, pB, pC, pD), NAME)', '# no panel export')
    return code

path = '/Volumes/Mac DS/subject10/reviews/parallel_work_s10_12/try_scan.R'
for bp, pp in [(0.40, 0.30), (0.55, 0.35)]:
    for seed in range(49, 61):
        open(path, 'w').write(build(seed, bp, pp))
        r = subprocess.run(['Rscript', path], cwd='/Volumes/Mac DS/subject10',
                           capture_output=True, text=True)
        a = f1.audit_pdf_print('/Volumes/Mac DS/subject10/results/figures/r/TRY_scan.pdf',
                               expected_width_mm=174)
        print('bp=%s pp=%s seed=%d  line_thru=%d  coll=%d  warn=%s'
              % (bp, pp, seed, len(a['line_through_text']), len(a['text_collisions']),
                 a['line_through_text'][:4]))
