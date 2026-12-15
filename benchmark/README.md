# scRevert Cross-Context Benchmark (v0.1)

**Task**: given a disease-cell transcriptional signature (Th2 vs Th1 polarization, Ota 2021),
rank gene knockouts by how much they are predicted to *reverse* that signature in CD4 T cells.
Ground truth: measured KD reversal in held-out donors (leave-one-donor-out, 4 folds) from a
genome-scale primary CD4 T-cell Perturb-seq dataset (donor-pair DE fits; candidates restricted
to on-target-significant knockdowns; 3,993 target|condition keys over Rest / Stim8hr / Stim48hr).

**Why it exists**: forward prediction accuracy does not certify inverse-design transfer.
Measured forward concordance between K562 and CD4T (median per-gene r = 0.311) coexists with
near-zero or negative cross-context reversal ranking (see leaderboard). In-context empirical
reversal reaches rho = +0.685.

**Submit**: `python evaluate.py preds.pkl --name YourMethod` where `preds.pkl` is a dict with
`genes` (output-axis symbols), `perts` (perturbed gene symbols), `P` (n_perts x n_genes
predicted deltas). The evaluator handles axis intersection, scoring, LODO folds and CIs.

**Files**: `data/cd4t_S_cache.pkl` (measured per-key x donor-pair reversal + magnitude),
`data/th2_th1_signature_ota2021.csv` (signature z-scores), `evaluate.py`, `leaderboard.csv`.

Caveats: single signature/context so far; model axes differ (scores computed on each model's
axis intersected with the signature); CPA entry reflects a degenerate training regime and is
kept as a documented negative result, not a fair estimate of CPA's ceiling.
