# Computational Cloning Designer — Validation & Fix Results

## 1. Summary

Four defects identified during the initial round of testing were fixed in the codebase: truncated ORFs no longer pass the `open reading frame` check, rejected user-requested enzyme pairs no longer distort `rank 1`, `--outdir` now propagates into the interactive prompt default, and the 25-point cap on the primer Tm penalty was removed. Four regression tests were added to `tests/integration/test_pipeline.py`, and the full suite is green (`201 passed in 29.70s`). All three example runs (`bte401-corrected`, `bte401`, and `TP53_pET28a`) were regenerated and verified against expected outcomes, with full figures and tables published in [`examples/README.md`](examples/README.md).

## 2. Environment

- **Python:** 3.13.14 (`.venv`)
- **Platform:** Windows (Windows-11-10.0.26200)
- **Date:** 2026-12-13
- **Starting commit:** `2ea318b` on branch `master`

## 3. Test suite

- **Command:** `.\.venv\Scripts\python.exe -m pytest tests -q`
- **Result:** `201 passed in 29.70s` (197 existing tests + 4 new regression tests in `tests/integration/test_pipeline.py`)

## 4. The four fixes

### 4.1 Fix 1 — `open reading frame` passes on a truncated ORF

- **Original finding:** In `bte401`, `construct_validation.csv` marked `open reading frame` as `PASS` (`"5 aa from the vector start codon at 5,071 to the first stop"`), which was misleading even though four downstream checks failed.
- **Cause:** `ccd/assemble.py`, `validate()` (line 148): `c.add("open reading frame", "PASS" if stop >= 0 else "FAIL", ...)` checked only whether *any* stop codon was reached downstream.
- **Change:** Required both `stop >= 0` and `spans` (`orf_start <= c.insert_start and orf_start + 3 * len(coding) >= c.insert_end`); otherwise reports `FAIL` with the truncation residue count, stop position, and bp shortfall to `c.insert_end`.
- **Observed before/after (`bte401` `construct_validation.csv`):**
  - **Before:** `PASS`, `"5 aa from the vector start codon at 5,071 to the first stop"`
  - **After:** `FAIL`, `"truncated at 5 aa (stop at 5,086, 1,153 bp short of insert end at 6,239)"`
  - `bte401-corrected` and `TP53_pET28a` remain `PASS` (`428 aa` and `421 aa`, respectively).
- **Regression test:** `test_truncated_orf_fails_open_reading_frame_check` in `tests/integration/test_pipeline.py`.

### 4.2 Fix 2 — Rejected requested pair forced to `rank 1`

- **Original finding:** In `bte401`, `XbaI + XhoI` (score `79.2`, `REJECTED`) appeared at `rank 1` above `NdeI + XhoI` (score `94.8`, `accepted`).
- **Cause:** `ccd/pipeline.py` (line 221): `pairs.insert(0, chosen)` spliced the evaluated requested pair to index `0` before assigning `rank = i + 1`.
- **Change:** Appended `chosen` to `pairs`, re-sorted with `pairs.sort(key=lambda r: (r.passed, r.score), reverse=True)`, added a `requested` column (`yes`/`no`) to `enzyme_pairs_ranked.csv`, ensured a requested pair outside the top 20 is still appended with its true rank, and added the requested pair's score and verdict to the section 3 narrative in `_narrative()`.
- **Observed before/after (`bte401` `enzyme_pairs_ranked.csv`):**
  - **Before:** Row 1 was `rank=1, XbaI + XhoI, 79.2, REJECTED`; `NdeI + XhoI` was `rank=2, 94.8, accepted`.
  - **After:** Row 1 is `rank=1, NdeI + XhoI, 94.8, accepted, requested=no`; all accepted pairs (`ranks 1–3`) precede all rejected pairs; `XbaI + XhoI` is `rank=41, 79.2, REJECTED, requested=yes`, and is still selected and rejected for removing `RBS`.
- **Regression test:** `test_rejected_requested_pair_keeps_sorted_rank_and_is_marked` in `tests/integration/test_pipeline.py`.

### 4.3 Fix 3 — Interactive prompt ignores `--outdir`

- **Original finding:** Passing `--outdir examples` in interactive mode still displayed `Output directory [output]:`.
- **Cause:** `run_designer.py` (lines 67–71): `prompt_for_request()` ran with default `CloningRequest()` (`outdir="output"`), and `args.outdir` overwrote `req.outdir` afterward.
- **Change:** Passed `CloningRequest(outdir=args.outdir)` into `prompt_for_request()` when `args.outdir` is set, and applied `args.outdir` post-load only for `--config` and `--preset`.
- **Observed before/after (`python run_designer.py --outdir examples`):**
  - **Before:** `Output directory [output]:`
  - **After:** `Output directory [examples]:` and output lands in `examples\TP53_pET28a`.
- **Regression test:** `test_interactive_prompt_uses_cli_outdir_as_default` in `tests/integration/test_pipeline.py`.

### 4.4 Fix 4 — Primer Tm penalty capped at 25 points

- **Original finding:** In `TP53_pET28a`, forward candidates `F3`, `F4`, and `F5` all scored `68.0` despite Tm deviations of +6.3 °C, +9.1 °C, and +11.0 °C.
- **Cause:** `ccd/primers.py`, `_score()` (line 81): `score -= min(dtm * 4.0, 25)` capped the Tm penalty for any primer >6.25 °C from 60 °C. Checking all other penalties in `_score()` confirmed none of the others (`gc`, `hairpin_tm`, `homodimer_tm`, `gc5`, 3' G/C clamp, homopolymer run) have a per-term cap—they are fixed-step deductions, and only the final score is clamped at `0.0`.
- **Change:** Replaced `min(dtm * 4.0, 25)` with `dtm * 4.0`.
- **Observed before/after (`TP53_pET28a` `primer_candidates.csv`, forward candidates):**
  - **Before:** `F1=69.0` (20 nt, 65.5 °C), `F2=68.4` (21 nt, 65.6 °C), `F3=68.0` (22 nt, 66.3 °C), `F4=68.0` (26 nt, 69.1 °C), `F5=68.0` (27 nt, 71.0 °C).
  - **After:** `F1=69.0` (20 nt, 65.5 °C), `F2=68.4` (21 nt, 65.6 °C), `F3=67.9` (22 nt, 66.3 °C), `F4=65.9` (18 nt, 63.3 °C), `F5=64.4` (19 nt, 64.2 °C). Five distinct scores; `F4`/`F5` reordered to prefer the closer-Tm 18–19 nt candidates over 26–27 nt candidates.
  - Similarly, in `BTE401_TMEM43_corrected`, `R5` changed from `28 nt` (71.7 °C, `53.0`) to `22 nt` (64.8 °C, `52.6`).
  - Construct lengths were unchanged (`6,493 bp`, `6,401 bp`, `6,472 bp`), confirming insert length comes from the CDS, not the primers.
- **Regression test:** `test_primer_tm_penalty_is_not_capped_at_25` in `tests/integration/test_pipeline.py`.

## 5. The three runs

| Run | Enzyme pair | Verdict | Rejection reason (verbatim) | Construct length | Failed construct checks | Unresolved |
|---|---|---|---|---:|---|---|
| `bte401-corrected` | `NdeI + XhoI` | accepted | — | `6,493 bp` | None | None |
| `bte401` | `XbaI + XhoI` | REJECTED | `digest removes protected vector feature(s): RBS` | `6,401 bp` | `open reading frame`, `insert translated in frame`, `insert protein present in the reading frame`, `N-terminal tag in frame`, `C-terminal tag fused` | `the selected pair XbaI + XhoI fails a mandatory check: digest removes protected vector feature(s): RBS` |
| `TP53_pET28a` | `NdeI + XhoI` | accepted | — | `6,472 bp` | None | None |

See [`examples/README.md`](examples/README.md) for the complete figure gallery and tables.

## 6. Verification

- `bte401-corrected`: Matches expected outcome (`NdeI + XhoI` accepted, `6,493 bp`, 0 failed checks, 0 unresolved, `428 aa` ORF = `MGSSHHHHHHSSGLVPRGSH` + 400 aa TMEM43 + `LEHHHHHH` + stop).
- `bte401`: Matches expected outcome (`XbaI + XhoI` REJECTED for removing `RBS`, `6,401 bp`, 5 failed checks including `open reading frame`, `N-terminal tag in frame`, and `C-terminal tag fused`).
- `TP53_pET28a`: Matches expected outcome (`NdeI + XhoI` accepted, `6,472 bp`, 0 failed checks, `421 aa` ORF = `MGSSHHHHHHSSGLVPRGSH` + 393 aa TP53 + `LEHHHHHH` + stop).

## 7. Figure review

Opened `fig_primer_map.png` and `fig_enzyme_scores.png` for all three regenerated runs:

1. **Legend/footer overlap in `fig_primer_map.png` (all 3 runs):** At the bottom-left, the legend item `forward annealing` overlaps the source note (`Computed by Computational Cloning Designer 0.2.0 from ...`).
2. **Hard mid-word truncation in `fig_enzyme_scores.png` (all 3 runs):** Rejection reasons inside grey bars are sliced at 46 characters without an ellipsis (e.g., `rejected — HpaI site at 3,741 lies outside the declared i`, `rejected — XhoI lies downstream of NdeI in the vector (6,`), leaving unused bar width to the right.
3. **Requested pair omitted from `fig_enzyme_scores.png` in `bte401`:** Because `fig_enzyme_scores.png` plots only `pairs[:12]` and Fix 2 moved `XbaI + XhoI` to its true sorted rank (`41`), `XbaI + XhoI` is no longer visible in `bte401`'s enzyme score chart.

## 8. Limitations

- Every result is purely computational; the predicted restriction-digest gel (`fig_digest_gel.png`) and Sanger sequencing coverage (`fig_sanger_coverage.png`) are *in silico* predictions, not experimental evidence.
- **G-07** (cleavage efficiency close to a fragment end) remains open; the 5' leader-base length (`TTTT` by default) is an unvalidated user input.
- Primer specificity against the host genome or vector backbone is not BLAST-checked.
- Restriction-enzyme buffer compatibility, heat-inactivation, and star activity are not modelled.

## 9. Remaining weaknesses

1. **`fig_primer_map.png` legend/footer collision:** The legend and footer share the same bottom vertical band in all three runs.
2. **`fig_enzyme_scores.png` truncation & omission of low-ranked requested pairs:** Cutting `p.reasons[0][:46]` mid-word looks broken, and plotting only `pairs[:12]` hides a user-requested pair (`XbaI + XhoI`, rank 41) from the chart in `bte401`.
3. **Interactive prompt `Output directory` with `--outdir`:** While `--outdir` now seeds the prompt default, if the user types a *different* path at `Output directory [examples]:`, `run_designer.py` honours it (which is consistent), but `--outdir` is documented as `"override the output root"`—the help text could be clearer about whether it sets the default or forces the root.
