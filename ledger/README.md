# Audit ledger (v2.0 §8)

These are the working notes behind §8 of the paper (post-publication audit, v2.0).

| File | What it is |
|---|---|
| `WAVE8-SYNTHESIS.md` | Wave-8 verdict table (KS-0, KS-1a/1b/2, BG-S1, BG-S2, BG-E, CP-1, IX-1, NT-1) |
| `WAVE9-SYNTHESIS.md` | Wave-9 verdict table (QR-1, KS-SPINE, BG-FUSE, BG-TN, NT-2, NT-3, CP-2, BG-L) |
| `WAVE8-FINDINGS-FOR-REVIEW.md` | Wave-8 findings, corrected for independent review |
| `WAVE9-FINDINGS-FOR-REVIEW.md` | Wave-9 findings, corrected for independent review |
| `FINDINGS.md` | Consolidated findings F1–F11 of the whole campaign |
| `JW1-joint-windows.md` | JW-1 audit of `joint-windows.md` (the theorem of §1; PASS) |

The scripts that produce the numbers quoted in these notes are under
`../scripts/W8_*`, `../scripts/W9_*` and `../scripts/JW1_joint_windows/`
(fast subset: `../scripts/run_all.sh`, step [8]).

Labels used in the notes: VERIFIED = read in a source or computed by a script;
DERIVED = argument written down; CONDITIONAL = rests on a named hypothesis;
SPECULATIVE = guess.
