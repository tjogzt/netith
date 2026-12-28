"""verify_consistency.py — automated data-integrity checks (dual mode).

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-08-23
Pipeline: control / test stage — see repository README

Modes:
  archive mode (results/submission/ archive present): full 32-check audit.
  release mode (no results/submission/ archive in a clean release checkout):
      runs release self-checks over MANIFEST.md, master_results.yaml and core
      root files; archive-dependent checks are printed as [SKIP] with reasons
      and are not counted as passed.

Usage: python3 scripts/08_tests/verify_consistency.py
Exit 0 = all executed checks pass; 1 = at least one executed check fails.
"""
import yaml, json, pandas as pd, numpy as np, os, re, sys, hashlib

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ARCHIVE_DIR = os.path.join(ROOT, "results", "submission")
ARCHIVE_MODE = os.path.isdir(ARCHIVE_DIR)
MODE = "archive" if ARCHIVE_MODE else "release"
problems = []
checks = 0
skips = []


def check(name, ok, detail="", count=True):
    global checks
    if count:
        checks += 1
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name} {detail}")
    if not ok:
        problems.append((name, detail))


def skip(name, reason):
    skips.append((name, reason))
    print(f"  [SKIP] {name} — {reason}")


ARCHIVE_SKIP_LABELS = [
    "master_results reproducibility: gdsc_netith_median",
    "master_results reproducibility: tcga_netith_median",
    "master_results reproducibility: drugs_n",
    "master_results reproducibility: imvigor_n",
    "master_results reproducibility: sc_patients",
    "master_results reproducibility: vp_genes",
    "master_results reproducibility: crispr_genes",
    "master_results reproducibility: gse25066_n",
    "master_results reproducibility: coexpr_rho",
    "manuscript/SI/cover-letter files present",
    "RE HR=0.827",
    "FE HR=0.852",
    "GSE25066 OR 1.27",
    "GDSC median 5.70",
    "TCGA median 2.96",
    "drugs 276 FDR",
    "coexpr 0.34",
    "meta n 10,350",
    "Fig2B: 286 drugs",
    "Fig2C: GSE25066 306",
    "FigS12A: Visium 3,377",
    "TCGA NetITH n=11,069",
    "DATA_PACKAGE_MANIFEST exact references",
    "GDSC BH-FDR recomputation",
    "ctrpv2_ln_ic50 0.194",
    "ctrpv2_aac 0.133",
    "tcga_perSD HR 1.029",
    "tcga_perSD I2 0.0",
    "netith_vs_doubling 0.045",
    "random_subnet median 0.131",
    "gdsc_auc_doubling 0.042",
    "random_subnet empirical_p 0.042",
]


def run_archive():
    """Original full audit against historical results/submission artifacts."""
    # ── 1) master_results reproducibility ─────────────────────────────
    print("== 1) master_results.yaml reproducibility ==")
    master = yaml.safe_load(open(os.path.join(ROOT, "results/master_results.yaml")))["results"]

    # manual mapping: result_id -> (source, col, agg)
    # Paths point at the archived submission artifacts so the script runs from a
    # clean checkout without the intermediate per-module result directories.
    manual = {
        "gdsc_netith_median": ("results/submission/source_data/gdsc__gdsc_netith_cell_lines.csv", "NetITH", "median"),
        "tcga_netith_median": ("results/submission/source_data/tcga__tcga_netith.csv", "netith_bulk", "median"),
        "drugs_n": ("results/submission/source_data/gdsc__gdsc_drug_netith_correlations.csv", None, "count"),
        "imvigor_n": ("results/submission/tables/Supplementary_Table_21_imvigor210_netith_results.csv", None, "count"),
        "sc_patients": ("results/submission/tables/Supplementary_Table_25_coexpr_formulation_patients.csv", None, "count"),
        "vp_genes": ("results/submission/source_data/depmap__perturbation__virtual_perturbation_genome_wide.csv", None, "count"),
        "crispr_genes": ("results/submission/tables/Supplementary_Table_04_crispr_dependency_netith.csv", None, "count"),
        "gse25066_n": ("results/submission/tables/Supplementary_Table_26_gse25066_summary.json", None, "json:n"),
        "coexpr_rho": ("results/submission/tables/Supplementary_Table_25_coexpr_formulation_summary.json", None, "json:rho_coexpr_vs_netith_e"),
    }
    for rid, (src, col, agg) in manual.items():
        if rid not in master:
            continue
        try:
            p = os.path.join(ROOT, src)
            if not os.path.exists(p):
                raise FileNotFoundError(p)
            if agg.startswith("json:"):
                d = json.load(open(p))
                val = d.get(agg.split(":", 1)[1])
                val = round(float(val), 3) if isinstance(val, float) else val
            elif agg == "count":
                val = len(pd.read_csv(p))
            else:
                df = pd.read_csv(p)
                val = round(float(df[col].median()), 3)
            exp = master[rid]["value"]
            check(f"{rid} (master={exp}, re-extracted={val})", abs(float(exp) - float(val)) < 0.0015)
        except Exception as e:
            check(rid, False, f"re-extraction failed: {e}")

    # ── 2) Manuscript/SI/cover key-number cross-check ─────────────────
    print("== 2) Manuscript/SI/cover letter key numbers ==")
    ms_p, si_p, cl_p = (
        os.path.join(ROOT, "results/MANUSCRIPT_DRAFT.md"),
        os.path.join(ROOT, "results/submission/Supplementary_Information.md"),
        os.path.join(ROOT, "docs/COVER_LETTER.md"),
    )
    missing_text = [p for p in (ms_p, si_p, cl_p) if not os.path.exists(p)]
    if missing_text:
        check("manuscript/SI/cover-letter files present", False, str(missing_text))
        ms = si = cl = ""
    else:
        ms = open(ms_p).read()
        si = open(si_p).read()
        cl = open(cl_p).read()
        check("manuscript/SI/cover-letter files present", True)
    all_text = ms + si + cl
    pairs = [
        ("RE HR=0.827", "RE HR", "0.827"),
        ("FE HR=0.852", "FE HR", "0.852"),
        ("GSE25066 OR 1.27", "OR=1.27", "1.27"),
        ("GDSC median 5.70", "median 5.70", "5.70"),
        ("TCGA median 2.96", "median 2.96", "2.96"),
        ("drugs 276 FDR", "276 FDR", "276"),
        ("coexpr 0.34", "ρ=0.34", "0.34"),
        ("meta n 10,350", "10,350", "10350"),
    ]
    for name, needle, val in pairs:
        check(name, needle in all_text or val in all_text, f"(needle: {needle})")

    # ── 3) Figure-legend n vs source data ─────────────────────────────
    print("== 3) Figure legend n vs source data ==")
    fig_map = [
        ("Fig2B: 286 drugs", "results/submission/source_data/gdsc__gdsc_drug_netith_correlations.csv", None, 286),
        ("Fig2C: GSE25066 306", "results/submission/tables/Supplementary_Table_26_gse25066_netith_pcr.csv", None, 306),
        ("FigS12A: Visium 3,377", "results/submission/source_data/depmap__spatial_visium_radial_profile.csv", "n_spots", 3377),
        ("TCGA NetITH n=11,069", "results/submission/source_data/tcga__tcga_netith.csv", None, 11069),
    ]
    for name, src, col, exp_n in fig_map:
        p = os.path.join(ROOT, src)
        if os.path.exists(p):
            df = pd.read_csv(p)
            n = int(df[col].sum()) if col else len(df)
            check(f"{name} (source n={n})", n == exp_n)
        else:
            check(name, False, "source missing")

    # ── 4) Manifest file existence ────────────────────────────────────
    print("== 4) DATA_PACKAGE_MANIFEST referenced files exist ==")
    mani = open(os.path.join(ROOT, "results/submission/DATA_PACKAGE_MANIFEST.md")).read()
    refs = sorted(set(re.findall(r"`(results/[^`]+\.(?:csv|json|pdf|png))`", mani)))
    # skip wildcard patterns (*) and composite paths (.md/.docx entries that list .pdf/.png alongside)
    exact = [r for r in refs if "*" not in r and not re.search(r"\.(?:md|tex)/", r)]
    missing = [r for r in exact if not os.path.exists(os.path.join(ROOT, r))]
    check(f"{len(exact)} exact manifest references, {len(missing)} missing", len(missing) == 0, str(missing[:5]))

    # ── 5) BH-FDR recomputation from source CSV (review-batch-A check 23) ──
    print("== 5) GDSC BH-FDR recomputation (review-batch-A check 23) ==")
    try:
        dc = pd.read_csv(os.path.join(ROOT, "results/submission/source_data/gdsc__gdsc_drug_netith_correlations.csv"))
        pv = dc["p_spearman"].values
        order = np.argsort(pv)
        ranks = np.argsort(order)
        n = len(pv)
        q = pv[order] * n / np.arange(1, n + 1)
        q = np.minimum.accumulate(q[::-1])[::-1]
        bh_q = np.clip(q[ranks], 0, 1)
        n_sig = int((bh_q < 0.05).sum())
        exp = int(master["drugs_fdr"]["value"])
        needle_ok = "276 FDR" in all_text
        check(
            f"BH FDR<0.05 from p_spearman = {n_sig} (master drugs_fdr = {exp}; "
            f"manuscript needle '276 FDR' present = {needle_ok})",
            n_sig == exp and needle_ok,
            f"BH={n_sig}, master={exp}, needle={needle_ok}",
        )
    except Exception as e:
        check("BH FDR recomputation", False, str(e))

    # ── 6) Revision-analyses headline numbers vs JSON sources ─────────
    print("== 6) Revision analyses headline numbers ==")

    def _j(path):
        return json.load(open(os.path.join(ROOT, path)))

    rp = _j("results/readout_panels/readout_comparison_summary.json")
    mt = _j("results/meta_analysis/continuous/summary.json")
    dt = _j("results/control/doubling_time/summary.json")
    rn = _j("results/control/random_subnetwork/summary.json")

    new_vals = [
        ("ctrpv2_ln_ic50 0.194", round(rp["ctrp"]["ln_ic50_raw"]["median_rho"], 3), 0.194),
        ("ctrpv2_aac 0.133", round(rp["ctrp"]["aac_raw_sign_flipped"]["median_rho"], 3), 0.133),
        ("tcga_perSD HR 1.029", round(mt["primary_per_sd_REML_HK"]["hr"], 3), 1.029),
        ("tcga_perSD I2 0.0", round(mt["primary_per_sd_REML_HK"]["I2"], 1), 0.0),
        ("netith_vs_doubling 0.045", round(dt["rho_netith_vs_doubling_time"], 3), 0.045),
        ("random_subnet median 0.131", round(rn["random_netith_median_rho"]["50%"], 3), 0.131),
        ("gdsc_auc_doubling 0.042", round(dt["auc"]["median_rho_raw"], 3), 0.042),
        ("random_subnet empirical_p 0.042", round(rn["empirical_p_focused_netith_ge_random"], 3), 0.042),
    ]
    for name, got, want in new_vals:
        check(name, got == want, f"json={got} spec={want}")

    # NER-3 reconciliation (three explicit assertions; keep legacy 32-check counter)
    n3p = os.path.join(ROOT, "results/depmap/ner/ner3_drug_sensitization.csv")
    n3 = pd.read_csv(n3p)
    n3_top = n3.sort_values("slope_ic50_per_netith", ascending=False).head(20)
    n3_range_ok = int(n3_top["n_cells"].min()) == 191 and int(n3_top["n_cells"].max()) == 909
    n3_pos_ok = int((n3["slope_ic50_per_netith"] > 0).sum()) == 284 and len(n3) == 286
    n3_sub = n3[n3["n_cells"] >= 500]
    n3_overlap = len(set(n3_sub.sort_values("slope_ic50_per_netith", ascending=False).head(20)["drug"]) & set(n3_top["drug"]))
    n3_sens_ok = len(n3_sub) == 270 and n3_overlap == 17
    check("NER-3 top-20 n range 191-909", n3_range_ok, f"n={int(n3_top['n_cells'].min())}-{int(n3_top['n_cells'].max())}", count=False)
    check("NER-3 positive slopes 284/286", n3_pos_ok, f"positive={int((n3['slope_ic50_per_netith'] > 0).sum())}, total={len(n3)}", count=False)
    check("NER-3 n>=500 retains 17/20", n3_sens_ok, f"n_sub={len(n3_sub)}, overlap={n3_overlap}/20", count=False)


def run_release():
    """Self-checks available in a clean release tree without archived results."""
    print("== skipped archive-dependent checks (not counted as passed) ==")
    for label in ARCHIVE_SKIP_LABELS:
        skip(label, "requires results/submission/ archive")

    print("== release tree self-checks ==")
    manifest_path = os.path.join(ROOT, "MANIFEST.md")
    rows = []
    if os.path.exists(manifest_path):
        manifest_text = open(manifest_path).read()
        rows = re.findall(r"^\| `([^`]+)` \| (\d+) \| `([0-9a-f]{64})` \|$", manifest_text, re.M)
    ignore_dirs = {".git", ".pytest_cache", "__pycache__", ".checkpoint"}
    tree_files = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in ignore_dirs]
        for fn in filenames:
            rel = os.path.relpath(os.path.join(dirpath, fn), ROOT).replace(os.sep, "/")
            if rel == "MANIFEST.md" or rel == ".git" or fn == ".DS_Store" or rel.endswith(".pyc"):
                continue
            tree_files.append(rel)
    check(
        "release/MANIFEST.md entries match tree files minus 1",
        len(rows) == len(tree_files),
        f"(entries={len(rows)}, tree_files={len(tree_files) + 1}, expected_entries={len(tree_files)})",
    )

    missing = [rel for rel, _, _ in rows if not os.path.exists(os.path.join(ROOT, rel))]
    check("release/MANIFEST.md listed files exist", len(rows) > 0 and len(missing) == 0, str(missing[:5]))

    bad = []
    for rel, size_s, digest in rows:
        p = os.path.join(ROOT, rel)
        if not os.path.exists(p):
            continue
        if os.path.getsize(p) != int(size_s) or hashlib.sha256(open(p, "rb").read()).hexdigest() != digest:
            bad.append(rel)
    check("release/MANIFEST.md sizes and SHA-256 match", len(rows) > 0 and len(bad) == 0, str(bad[:5]))

    master_ok = False
    master_detail = ""
    try:
        master_doc = yaml.safe_load(open(os.path.join(ROOT, "results/master_results.yaml")))
        master_ok = isinstance(master_doc, dict) and isinstance(master_doc.get("results"), dict) and len(master_doc["results"]) > 0
        master_detail = f"(result_ids={len(master_doc.get('results', {})) if isinstance(master_doc, dict) else 0})"
    except Exception as e:
        master_detail = f"({e})"
    check("release/results/master_results.yaml loadable", master_ok, master_detail)

    core = ["README.md", "CITATION.cff", "LICENSE", "environment.yml"]
    missing_core = [f for f in core if not os.path.exists(os.path.join(ROOT, f))]
    check("release/core root files present", len(missing_core) == 0, str(missing_core))


print(f"MODE={MODE}")
print(f"ARCHIVE_DIR={'present' if ARCHIVE_MODE else 'absent'}: {ARCHIVE_DIR}")
if ARCHIVE_MODE:
    run_archive()
else:
    run_release()

print(f"\nMODE={MODE}")
print(f"CHECKS_EXECUTED={checks}")
print(f"CHECKS_SKIPPED={len(skips)}")
if skips:
    print("SKIPPED_CHECKS=" + " | ".join(name for name, _ in skips))
if problems:
    for name, d in problems:
        print(f"  FAIL: {name} {d}")
    sys.exit(1)
if ARCHIVE_MODE:
    print("ALL CONSISTENCY CHECKS PASSED")
else:
    print("RELEASE SELF-CHECKS PASSED")
