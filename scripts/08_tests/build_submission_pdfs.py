#!/usr/bin/env python3
"""Rebuild the legacy submission PDFs (MANUSCRIPT_DRAFT.pdf, Supplementary_Information.pdf)
from the markdown sources, with main figures embedded at first-citation positions.

Usage:
    python3 scripts/08_tests/build_submission_pdfs.py
Runs pandoc (md -> tex), injects figure floats, fixes supplementary figure widths,
then compiles with xelatex (two passes each). Output dir: results/submission/.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : results/MANUSCRIPT_DRAFT.md; results/submission/Supplementary_Information.md; results/submission/latex_header.tex; results/submission/figures/*.pdf; scripts/08_tests/tex/*
Outputs : results/submission/{MANUSCRIPT_DRAFT.pdf, Supplementary_Information.pdf}
"""
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SUB = ROOT / "results" / "submission"
MS_MD = ROOT / "results" / "MANUSCRIPT_DRAFT.md"
SI_MD = SUB / "Supplementary_Information.md"
HEADER = SUB / "latex_header.tex"
import os as _os

XELATEX = (shutil.which("xelatex")
           or _os.environ.get("NETITH_XELATEX", "xelatex"))
_os.environ["TEXINPUTS"] = str(ROOT / "scripts" / "08_tests" / "tex") + ":" + _os.environ.get("TEXINPUTS", "")

FIG_FILES = {1: "Fig1_netith_definition_distribution.pdf",
             2: "Fig2_drug_response_clinical.pdf",
             3: "Fig3_robustness_construct_validity.pdf",
             4: "Fig4_ner_hypothesis_generation.pdf"}
FIG_W = {1: 1.0, 2: 0.90, 3: 0.85, 4: 1.0}

SI_W = {1: 1.0, 2: 1.0, 3: 0.55, 4: 0.25, 5: 0.55, 6: 1.0, 7: 0.55, 8: 0.80,
        9: 1.0, 10: 0.95, 11: 1.0, 12: 1.0, 13: 1.0, 14: 1.0, 15: 1.0,
        16: 1.0, 17: 1.0}


def run(cmd, **kw):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        print("FAILED:", cmd)
        print(r.stdout[-800:], r.stderr[-800:])
        sys.exit(1)
    return r


def pandoc(src, dst):
    run(f"pandoc {shlex.quote(str(src))} -o {shlex.quote(str(dst))} --standalone "
        f"-V CJKmainfont=STSong -V 'mainfont=STIX Two Text' -H {shlex.quote(str(HEADER))}")


def escape_tex(s):
    return (s.replace("%", "\\%").replace("#", "\\#")
             .replace("_", "\\_").replace("&", "\\&"))


def build_manuscript():
    pandoc(MS_MD, SUB / "MANUSCRIPT_DRAFT.tex")
    tex = (SUB / "MANUSCRIPT_DRAFT.tex").read_text()
    ms_md = MS_MD.read_text()

    # 1) extract figure legends from the markdown FIGURE LEGENDS section
    legends = {}
    m = re.search(r"##\s*Figure legends\s*(.*?)(?=\n## )", ms_md, flags=re.S | re.I)
    assert m, "FIGURE LEGENDS section not found in manuscript md"
    block = m.group(1)
    for lm in re.finditer(r"\*\*Figure (\d): (.*?)\*\*", block):
        n = int(lm.group(1))
        start = lm.end()
        nxt = re.search(r"\*\*Figure \d:", block[start:])
        end = start + (nxt.start() if nxt else len(block) - start)
        cap = lm.group(2) + " " + " ".join(x.strip() for x in block[start:end].split("\n") if x.strip())
        legends[n] = re.sub(r"\*\*(.+?)\*\*", r"\1", cap)

    # 2) remove the pandoc FIGURE LEGENDS section (captions move into floats)
    tex = re.sub(r"\\subsection\{Figure\s+legends\}.*?(?=\\subsection\{Supplemental\s+information\})",
                 "", tex, flags=re.S | re.I)

    # 3) inject figure floats at first-citation positions
    added = set()
    for n in (1, 2, 3, 4):
        m = re.search(r"(?<!Supplementary )Fig\.\s*%d[a-h]?\b" % n, tex)
        assert m, "first citation of Fig. %d not found in pandoc tex" % n
        pos = m.start()
        # place the float after the paragraph containing the citation:
        # find the blank line that ends that paragraph
        par_end = tex.find("\n\n", pos)
        if par_end < 0:
            par_end = len(tex)
        w = FIG_W[n]
        cap = escape_tex(legends[n])
        cap = re.sub(r"\*([^*]+)\*", r"\\textit{\1}", cap)
        flt = ("\n\n\\begin{figure}[htbp]\n\\centering\n"
               "\\includegraphics[width=%.2f\\textwidth]{figures/%s}\n\n"
               "{\\small\\setlength{\\leftskip}{0pt}\\setlength{\\rightskip}{0pt}\\textbf{Figure %d.} %s\\par}\n\\end{figure}\n\n"
               % (w, FIG_FILES[n], n, cap))
        # insert AFTER the paragraph that first cites it
        tex = tex[:par_end + 2] + flt + tex[par_end + 2:]
        added.add(n)
    print("manuscript figures injected:", sorted(added))
    # make DOI URLs breakable so reference lines do not overrun the right margin
    tex = re.sub(r"(?<!\\url\{)(https://doi\.org/[^\s}]+)", r"\\url{\1}", tex)

    (SUB / "MANUSCRIPT_DRAFT.tex").write_text(tex)
    for _ in range(2):
        run(f"{XELATEX} -interaction=nonstopmode MANUSCRIPT_DRAFT.tex > /tmp/legacy_ms.log 2>&1",
            cwd=str(SUB))


def build_si():
    pandoc(SI_MD, SUB / "Supplementary_Information.tex")
    tex = (SUB / "Supplementary_Information.tex").read_text()
    # S8: tested at 0.80 textwidth; displayed width 132.7 mm, source 84.7 mm with 8.5 pt text -> 13.3 pt effective; 0.55 exception removed.
    tex = tex.replace("\\includegraphics[keepaspectratio,alt={Supplementary Figure 8}]{figures/FigS8_crispr_volcano.png}", "\\includegraphics[keepaspectratio,width=0.80\\textwidth,alt={Supplementary Figure 8}]{figures/FigS8_crispr_volcano.png}")
    # fix widths for tall single-column figures (pandoc defaults to full textwidth)
    for n, w in SI_W.items():
        if w >= 1.0:
            continue
        fname = f"FigS{n}_"
        tex = re.sub(r"(\\includegraphics\{)(figures/" + fname + r"[^}]+)(\})",
                     lambda m: m.group(1) + m.group(2) + m.group(3),
                     tex)
        # pandoc emits \includegraphics{figures/FigS4_...png} -> add width option
        tex = re.sub(r"(\\includegraphics)\{(figures/" + fname + r"[^}]+)\}",
                     r"\1[width=%.2f\\textwidth]{\2}" % w, tex)
    (SUB / "Supplementary_Information.tex").write_text(tex)
    for _ in range(2):
        run(f"{XELATEX} -interaction=nonstopmode Supplementary_Information.tex > /tmp/legacy_si.log 2>&1",
            cwd=str(SUB))


def qa(name, pdf, log):
    r = subprocess.run(f"grep -ciE '^!|missing character' {log} && pdfinfo {pdf} | grep Pages",
                       shell=True, capture_output=True, text=True, cwd=str(SUB))
    print(name, "->", r.stdout.strip().replace("\n", "; "))


if __name__ == "__main__":
    build_manuscript()
    build_si()
    qa("MANUSCRIPT_DRAFT", "MANUSCRIPT_DRAFT.pdf", "/tmp/legacy_ms.log")
    qa("Supplementary_Information", "Supplementary_Information.pdf", "/tmp/legacy_si.log")
    print("done")
