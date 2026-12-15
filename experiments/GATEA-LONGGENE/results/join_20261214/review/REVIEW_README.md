# Review package: protocol 47 — cross-window joiner for T2 long-gene splits (coding-rna project)

This repository is a **review package** for an independent audit. The author's preliminary verdict is **STOP** (negative); it is to be treated as an *unverified claim*. Please read the code and the intermediate tables, not only the summary.

## What was done (author's description — please verify)

- Model T2 (PlantCAD2 encoder + linear role head + exact gene-grammar decoder; 15 roles: 0 background, 1–3 CDS phase, 4–6 intron, 7–9 donor, 10–12 acceptor, 13 start, 14 stop) splits long genes: a long intron's middle is decoded as intergenic, so one reference gene becomes two or more predicted genes. Descriptive quantification: `protocol/split_audit_20261213_README.md`.
- Protocol 47 (`protocol/47_cross_window_joiner_protocol.md`, frozen before any joiner result, user-approved criteria) defines a post-hoc joiner, no training:
  1. candidate pairs = adjacent same-strand predicted genes with 1 kb ≤ gap < 16 kb, no opposite-strand predicted gene fully inside the gap, min(log_p) < t;
  2. runs = chains of candidate pairs; region = run span ± 2 kb; region re-encoded once (candidate strand);
  3. every segmentation (2^(k−1)) decoded with background forbidden inside each joined block; score S = decoder total gain;
  4. choose argmax S + δ·(#joins), ties → fewer joins; if the choice joins nothing, keep the original genes; else replace the run's genes (and any same-strand gene overlapping the new genes) by the region-path genes overlapping the run span;
  5. (t, δ) chosen on DEV fit+select blocks (two training-species chromosomes, Arabidopsis NC_003074.8 and rice NC_089041.1), confirmed on DEV gate; panel (10 independent plant species, CORE10) evaluated once.
- Panel criteria (§5): ≥10 kb recall gain ≥ 5 points with 95% CI lower > 0; median-of-10 F1 change ≥ 0 with CI lower > −0.3; ≥ 7/10 species F1 not lower. All three → GO; otherwise STOP.

## Files

| Path | What |
|---|---|
| `protocol/47_cross_window_joiner_protocol.md` | the pre-registration (sha256 350455d0…ce4b at commit time); §9 results not yet written |
| `protocol/38_…`, `protocol/44_…` | earlier gate A (long-gene diagnosis) and local/global decoupling reports, for context |
| `protocol/DECISION_CARD.md`, `protocol/split_audit_20261213_README.md` | the descriptive split quantification and the decision card that led to protocol 47 |
| `code/gatea/join_prep.py` | §3.1–3.3 candidate runs |
| `code/gatea/join_infer.py` | §3.3–3.4 GPU re-encoding + masked decoding of every segmentation |
| `code/gatea/join_score.py` | §4 DEV selection + gate, §5 panel verdict + bootstrap, §6 descriptive grid |
| `code/gatea/join_diag.py` | descriptive: why accepted joins still miss |
| `code/gatea/run_join.sh` | the driver actually run (stages S1–S7) |
| `code/gatea/gatea_decode.py`, `gatea_masks.py`, `gatea_infer.py` | masked copy of the frozen decoder (unmasked = frozen decoder bit-for-bit; test in `code/tests/test_gatea_decode.py`), coordinate conventions for '-' strand |
| `code/m34_context/` | the frozen inference / posterior code that produced baseline predictions and log_p (imported, not edited) |
| `data/panel/baseline_post_T2.tgz` | panel baseline predictions with per-gene `log_p` (`post_T2/<species>/tau1/<contig>_<strand>.json`) |
| `data/panel/references.tsv.gz` | panel references (CDS-evaluable primary transcripts; `cds_exons` half-open, genomic ascending) |
| `data/panel_totals.json` | report-31 baseline tp / n_pred / n_ref per species (the baseline must reproduce these) |
| `data/dev/` | DEV baseline re-run (chains + posterior), DEV references, `data/dev_split_manifest_buffer.json` (1 Mb blocks → fit/select/gate) |
| `results/panel_runs.jsonl`, `results/dev_runs.jsonl` | candidate runs |
| `results/redecode_res.tgz` | every re-decoded segmentation (`panel_join/res/<id>.json`, `dev_join/res/<id>.json`) |
| `results/dev_result.json` | DEV grid, selection, gate |
| `results/panel_result.json` | panel verdict at the selected setting + descriptive grid |
| `results/diag_*.json` | descriptive miss analysis |
| `results/logs/`, `results/events.jsonl` | run logs |
| `sample_pack/sample_runs.json` | 30 runs (accepted hit / accepted miss / accepted different-reference / rejected; both strands): run record, all segmentations with S and chains, baseline genes both strands in the region, references in the region |
| `MANIFEST.tsv` | sha256 of every file |

## Conventions (please verify, do not assume)
- Coordinates: 0-based, half-open, genomic ascending, for both strands. '-' strand decoding works on the reverse complement; `gatea_masks.to_oriented` maps [g0, g1) to [L−(g1−ws), L−(g0−ws)).
- Hit = exact CDS chain match (strand + all CDS exon boundaries). Predictions counted as unique chains with CDS ≥ 96 bp; references as unique (strand, chain) keys, **not** CDS-filtered (this is how report 31 counted n_ref).
- log_p = gene-set posterior log-probability of each predicted gene under tau = 1 (`m34_context/m33_posterior.py`).
- `n_accepted` in `dev_result.json` counts accepted joins over both DEV chromosomes, not per subset (known reporting issue; dF1 / dhit10 are per subset).
- Raw potentials (logits) were deleted after decoding (~57 bytes/base/strand); they can be regenerated with `join_infer.py` for any run id.

## Author's numbers (to be verified)
- DEV: selected t = −2, δ = 1 (fit+select dF1 +0.036, dhit10 +1); gate dF1 = 0.
- Panel at t = −2, δ = 1: ≥10 kb recall 17.00 → 17.58 (+0.58, CI [0.48, 0.69]); median F1 +0.23 (CI [0.20, 0.26]); 10/10 species F1 not lower; verdict STOP (criterion 1 fails).
- 784 accepted runs; joined seams labelled by references: same-reference 740, different-reference 11, no-reference 59.

## Questions for the reviewer
1. Is the implementation faithful to protocol 47 §3–§5 (candidate rule, segmentation masks, acceptance rule, replacement, DEV selection rule incl. tie-breaking, gate, bootstrap, criteria)?
2. Coordinate / strand handling of masks and chains on the '-' strand.
3. Any leakage of reference information into candidate selection, acceptance or parameter selection.
4. Is the baseline correctly reproduced (report-31 totals)?
5. Anything that would change the verdict (STOP).
