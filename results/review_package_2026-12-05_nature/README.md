# Nature-style review package, NetITH submission

Frozen 2026-12-05. This package contains a simulated three-reviewer Nature-style peer review of
the NetITH submission package, produced with the `nature-reviewer` skill.

- `REVIEW_PACKET.md` is the immutable input packet shared by the three reviewers (scope,
  assessment boundary, claim summary, common criteria, grounding rules, report skeleton).
- `MS_SNAPSHOT.md`, `SI_SNAPSHOT.md`, `CL_SNAPSHOT.md` are the frozen inputs.
- `INPUT_SHA256.txt` and `REPORTS_SHA256.txt` are the checksum locks for the inputs and the
  three frozen reports.
- `R1_report.md`, `R2_report.md`, `R3_report.md` are the three mutually blind reviewer reports.
- `REVIEW_PACKAGE.md` is the release package. It contains the review setup, the three frozen
  reports in full, the post-review cross-review synthesis and the risk and unsupported-claims
  section.

Reviewer emphasis briefs. Reviewer 1, technical soundness. Reviewer 2, originality and
scientific importance. Reviewer 3, interdisciplinary readership and readability.

Target and boundary. The manuscript is prepared for *Patterns* (Cell Press). The review applies
Nature-style criteria as requested. Figures, panel-level source data, Supplementary Tables 1 to
31 as data files and the code archive are not in the packet, so those elements are marked not
assessable rather than assumed defective.
