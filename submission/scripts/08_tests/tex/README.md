# Local TeX dependencies

`newunicodechar.sty` is vendored here because the project's XeLaTeX header
(`results/submission/latex_header.tex`) uses `\newunicodechar` and the TeX Live 2025
installation on this workstation does not ship the package. The file was generated from the
official CTAN source (`macros/latex/contrib/newunicodechar`, v1.2, LPPL-1.3c) by running
`newunicodechar.ins`. `build_submission_pdfs.py` prepends this directory to `TEXINPUTS`, so
rebuilds work without a system-wide install. On this workstation `xelatex` itself is exposed on
the default PATH through `/usr/local/bin/xelatex` (a wrapper that prepends
an env-selected xelatex `$NETITH_XELATEX` or the system `xelatex`); see `results/submission/ENVIRONMENT.txt`.
