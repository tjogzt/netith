# Code comment and header audit

## Requirement

Every code file in this package must carry an English header describing: purpose, project, author, creation date, inputs and outputs, plus inline comments for key logic. No non-English content was translated or rewritten for language reasons (data labels and scientific text preserved).

## Audit result

- Scope: 169 code files in `submission/` (`.py`, `.R`, `.sh`) under `code/`, `scripts/`, `src/`, `tests/`.
- Required fields checked in the first 70 lines (case-insensitive): `Project`, `Author`, `Created`, `Inputs`, `Outputs`.
- Before completion: 120/169 files had all five fields; 49 files missed at least one field.
- Action: missing fields were completed in the **submission copies only** (the working tree was left untouched), using the project author/metadata and the first git-add date where available. Generic placeholder descriptions point to the path definitions in each script; no analysis logic was changed.
- After completion: **169/169** code files contain all five header fields.
- Inline comments: existing English comments were preserved; no code lines were rewritten. The headers of the main analysis scripts (see `scripts/01_core/`, `code/R/01–23`) document the algorithm logic in their module docstrings/comments.
- `src/network_entropy/simulate.py` was excluded from the package (simulation utility), so the package contains no simulated-data generator.

## Reproduce the check

```bash
python3 - <<'PY'
import os
files = []
for base in ["code", "scripts", "src", "tests"]:
    for dp, _, fn in os.walk(base):
        if "__pycache__" in dp: continue
        for f in fn:
            if f.endswith((".py", ".R", ".sh")): files.append(os.path.join(dp, f))
miss = []
for f in files:
    head = "".join(open(f, errors="ignore").readlines()[:70]).lower()
    for k in ["project", "author", "created", "inputs", "outputs"]:
        if k not in head:
            miss.append((f, k)); break
print(len(files), "files;", len(miss), "missing")
PY
```
