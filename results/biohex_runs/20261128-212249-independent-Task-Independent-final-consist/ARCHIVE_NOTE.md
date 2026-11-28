# Archive note

- Fully committed trace: task.md, plan.json/md, metadata.json, costs.json, leader-brief.md,
  transcript.md, final-report.md, and the context/ input snapshots (referenced by SHA256 in
  metadata.json).
- `answers/`, `prompts/`, `raw/`, `calls.jsonl` hold the raw per-seat requests/responses and
  are left untracked to keep the repository small; they remain on disk for inspection.
- intl-nvidia (Nemotron 3.5 Super) was dispatched but failed with an OpenRouter TLS error
  (`SSL: UNEXPECTED_EOF_WHILE_READING`); it is recorded as absent (0 tokens, no output).
