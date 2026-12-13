# Computational Cloning Designer — Validation & Fix Results

## 1. Summary

Four defects identified during the initial round of testing were fixed in round 2, three figure defects identified during the round-2 figure review were fixed in round 3 (including Fix 7, a defect introduced by Fix 2 when moving `XbaI + XhoI` to rank 41 pushed it off the top-12 enzyme chart—caught only by inspecting the rendered image), and two more defects were fixed in round 4 (Fixes 8 and 9). Notably, Fixes 5 and 8 were the same coordinate-system bug at opposite edges of the figure—hand-tuned fraction coordinates colliding with inch-positioned `provenance()` and `title_block()` strips—and the GitHub push had silently failed in earlier rounds (leaving `origin/main` with only the initial `LICENSE` commit). Nine regression tests were added to `tests/integration/test_pipeline.py`, and the full suite is green (`206 passed in 31.59s`). All three example runs (`bte401-corrected`, `bte401`, and `TP53_pET28a`) were regenerated and verified against expected outcomes, with full figures and tables published in [`examples/README.md`](examples/README.md).

## 2. Environment

- **Python:** 3.13.14 (`.venv`)
- **Platform:** Windows (Windows-11-10.0.26200)
- **Date:** 2026-12-13
- **Starting commit:** `2ea318b` on branch `master`

## 3. Test suite

- **Command:** `.\.venv\Scripts\python.exe -m pytest tests -q`
- **Result:** `204 passed in 28.29s` (206 from round 4 minus 2 removed verification tests in `tests/integration/test_pipeline.py`: `test_sanger_plan_reports_read_direction` and `test_simulated_gel_lane_headers_do_not_overlap_title_block`)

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

## 4b. Round 3 — Fixes 5–7

### 4.5 Fix 5 — Primer-map legend collides with the provenance footer

- **Original finding:** In `fig_primer_map.png` across all three runs, the bottom-left legend item (`forward annealing`) overlapped the footer (`Computed by Computational Cloning Designer 0.2.0 from ...`).
- **Cause:** `ccd/figures.py`, `primer_map()` (line 493): `fig.legend(..., bbox_to_anchor=(0.5, 0.035))` used figure-fraction coordinates while `ccd/style.py`, `provenance()` (line 186) placed the footer at `0.18 / fig.get_figheight()` inches from the bottom. At 5 candidates (`fig_h = 5.2 in`), `0.035 * 5.2 = 0.182 in`, landing directly on the footer.
- **Change:** Anchored the legend in inches (`0.46 / fig_h`) and reserved a `1.12 in` bottom strip for the axes (`bot = 1.12 / fig_h`). Also audited `circular_plasmid_map()` and `cassette_map()` at multiple sizes: `cassette_map()` had `229.6 px` clearance, while `circular_plasmid_map()` (`ax` bottom `0.05`, `y=-0.035`) had a `-6.8 px` vertical overlap (`leg.y0 = 23.0 < prov.y1 = 29.8`) and was adjusted to `ax` bottom `0.08`, `y=-0.02`.
- **Observed before/after:**
  - **Before:** Legend overlapped `and OL989372.1` in `fig_primer_map.png`.
  - **After:** Legend sits cleanly above the footer at 3, 5, and 8 candidates (`leg.y0 > prov.y1` verified via renderer bounding boxes).
- **Regression test:** `test_primer_map_legend_does_not_overlap_footer` in `tests/integration/test_pipeline.py`.

### 4.6 Fix 6 — Rejection reasons sliced mid-word on `fig_enzyme_scores.png`

- **Original finding:** Grey bars in `fig_enzyme_scores.png` displayed mid-word truncated reasons without an ellipsis (e.g., `rejected — HpaI site at 3,741 lies outside the declared i`).
- **Cause:** `ccd/pipeline.py` (line 372): `p.reasons[0][:46]` sliced the string blindly before passing it to the figure.
- **Change:** Removed `[:46]` from `ccd/pipeline.py` and added `_shorten_reason(reason, max_len)` in `ccd/figures.py` inside `enzyme_score_chart()`, breaking on whitespace (stripping trailing punctuation) and appending `…`. Kept a shortened human-readable reason on the bar (rather than a cryptic code) since the full sentence is in `enzyme_pairs_ranked.csv`.
- **Observed before/after:**
  - **Before:** `rejected — HpaI site at 3,741 lies outside the declared i`
  - **After:** `rejected — HpaI site at 3,741 lies outside the declared…` (no mid-word cuts in any run).
- **Regression test:** `test_enzyme_score_chart_shortens_reasons_on_word_boundary` in `tests/integration/test_pipeline.py`.

### 4.7 Fix 7 — Enzyme score chart omits low-ranked requested pair (`bte401`)

- **Original finding:** After Fix 2 moved `XbaI + XhoI` to its true sorted rank (`41`), `bte401`'s `fig_enzyme_scores.png` omitted `XbaI + XhoI` entirely because the chart only plotted `pairs[:12]`.
- **Cause:** `ccd/pipeline.py` (line 373) and `ccd/figures.py` (`enzyme_score_chart()`, line 638) sliced `pairs[:12]` / `rows[:12]`.
- **Change:** In `ccd/pipeline.py`, appended `chosen` with `out_of_sequence=True`, `rank=pairs.index(chosen) + 1`, and `requested=True` when not in `pairs[:12]`. In `ccd/figures.py`, `enzyme_score_chart()` separates any `out_of_sequence` row below a dashed divider annotated `"outside top 12 (shown at true rank)"` and labels it `#41 XbaI + XhoI (requested)` in rejected grey styling.
- **Observed before/after:**
  - **Before (`bte401`):** `XbaI + XhoI` absent from `fig_enzyme_scores.png`.
  - **After (`bte401`):** `#41 XbaI + XhoI (requested)` (`79.2`, grey bar) appears below the top 12 with a dashed separator; `bte401-corrected` and `TP53_pET28a` remain top-12 only.
- **Regression test:** `test_enzyme_score_chart_includes_low_ranked_requested_pair` in `tests/integration/test_pipeline.py`.

## 4c. Round 4 — Fixes 8–9

### 4.8 Fix 8 — `title_block()` reserves no space, causing top-edge collisions

- **Original finding:** In `fig_digest_gel.png` (all 3 runs), the subtitle `"1 % agarose, 1 kb ladder · in-silico prediction"` collided with `"1 kb ladder"` (`in-silico predikbtiadder`). In `fig_primer_map.png` (all 3 runs), `"5' terminus (start of the coding sequence)"` touched the descenders of `"Primer3 nearest-neighbour; ..."`.
- **Cause:** `ccd/style.py`, `title_block()` (lines 167–183) drew eyebrow, title, and subtitle at `0.20`, `0.40`, and `0.74 in` from the top edge without returning or exposing the reserved strip height, while `ccd/figures.py` (`simulated_gel()` line 523, `primer_map()` line 426, and the other five figure functions) used hand-tuned fraction constants for axes tops.
- **Change:** Added `header_height(subtitle="")` in `ccd/style.py` (`0.98 in` with subtitle, `0.70 in` without), had `title_block()` return it, and updated all seven figure functions in `ccd/figures.py` to derive their axes top from `header_height(subtitle)` plus per-figure clearance (`0.38 in` for `simulated_gel()` lane headers and `primer_map()` subplot titles).
- **Observed before/after:**
  - **Before:** `fig_digest_gel.png` subtitle overlapped `"1 kb ladder"`; `fig_primer_map.png` subplot title touched subtitle descenders.
  - **After:** Clean separation in all 24 regenerated figures; verified via renderer bounding boxes for `simulated_gel` (3, 5, 7 lanes) and `primer_map` (3, 5, 8 candidates).
- **Regression tests:** `test_simulated_gel_lane_headers_do_not_overlap_title_block` and `test_primer_map_subplot_titles_do_not_overlap_title_block` in `tests/integration/test_pipeline.py`.

### 4.9 Fix 9 — `--outdir` CLI help text

- **Original finding:** `run_designer.py` line 59 documented `--outdir` as `"override the output root"`, even though in interactive mode it seeds the prompt default.
- **Cause:** `run_designer.py` (line 59) had not been updated when Fix 3 changed interactive `--outdir` handling.
- **Change:** Reworded `help=` to `"output root (overrides --preset/--config; seeds prompt default in interactive mode)"`.
- **Observed before/after:**
  - **Before:** `override the output root`
  - **After:** `output root (overrides --preset/--config; seeds prompt default in interactive mode)`

## 4d. Round 5 — Removal of simulated laboratory evidence

- **Decision & rationale:** By deliberate scope decision of the project owner, the tool no longer emits simulated laboratory evidence—anything that presents a predicted experimental result, and in particular a figure that imitates a photograph of a gel. The fragment-size arithmetic itself was accurate; what was removed is the entire category of predicted wet-lab verification outputs.
- **Removed:**
  - `ccd/verify.py` (entire module: `digest_fragments`, `colony_pcr`, `sanger_plan`, `verification_table`, `SANGER_READ`, `SANGER_DEAD_ZONE`).
  - `ccd/figures.py`: `simulated_gel()`, `sanger_coverage()`, and `LADDER_1KB`.
  - `ccd/pipeline.py`: verification step, gel/Sanger figure blocks, `verification_strategy.csv` and `colony_pcr_predictions.csv` writers, `ctx["tables"]["verification"]` / `ctx["tables"]["colony_pcr"]`, and `uncovered` limitation branch; progress labels updated to `[1/8]`–`[8/8]`.
  - `ccd/report.py`: replaced section 7's predicted tables and figures with a single prose paragraph under `"7. Verification (recommended laboratory work)"` containing no predicted sizes or numbers.
  - `tests/integration/test_pipeline.py`: removed `test_sanger_plan_reports_read_direction` and `test_simulated_gel_lane_headers_do_not_overlap_title_block`; updated `test_run_emits_the_zip_with_every_expected_artefact` to assert all 6 remaining figures and 8 remaining tables are present and all 4 removed artefacts are absent.
  - Updated `README.md`, `TEST_REPORT.md`, and `examples/README.md` to remove references to the retired outputs.
- **Before-and-after counts:**
  - **Test suite:** `206 passed` → `204 passed` (2 verification tests removed).
  - **Figures per run:** `8` (`16` PNG+SVG files) → `6` (`12` PNG+SVG files).
  - **Tables per run:** `10` CSVs → `8` CSVs.
  - **Removed artefacts under `examples/`:** 0 surviving.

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

Opened all 6 regenerated figures per run (18 PNGs total):

- **`fig_insert_restriction_map.png`, `fig_primer_map.png`, `fig_enzyme_scores.png`, `fig_vector_before.png`, `fig_recombinant.png`, `fig_cassette.png` (all 3 runs):** Numbered `FIGURE 1` through `FIGURE 6` with no gaps, matching captions, and clean header/footer spacing from round 4.

## 8. Limitations

- Every result is computational. The tool models the design and not the experiment, and makes no prediction of experimental outcomes by design.
- **G-07** (cleavage efficiency close to a fragment end) remains open; the 5' leader-base length (`TTTT` by default) is an unvalidated user input.
- Primer specificity against the host genome or vector backbone is not BLAST-checked.
- Restriction-enzyme buffer compatibility, heat-inactivation, and star activity are not modelled.

## 9. Remaining weaknesses

1. **Single-line `header_height()` assumption:** `header_height(subtitle)` assumes the title and subtitle each fit on a single line; an unusually long wrapped subtitle would exceed `0.98 in`.
2. **No automated bounding-box check for `circular_plasmid_map` outer labels:** While all 24 regenerated figures are clean visually, very dense GenBank annotations could still crowd outer callout labels.

## 10. Push status

- **Remote URL:** `https://github.com/Tafsirul22/Computational-Cloning-Designer`
- **Branch:** `main` (rebased onto `origin/main` root commit `9b9cf56` containing `LICENSE`)
