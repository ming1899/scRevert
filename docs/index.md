---
layout: default
title: scRevert benchmark leaderboard
---

# scRevert: disease-signature reversal benchmark — living leaderboard

**Task.** Rank genetic interventions by their predicted ability to reverse a disease
cell-state signature (Th2 vs Th1, Ota et al. 2021) in primary human CD4+ T cells.
**Truth.** Measured reversal scores from held-out donor pairs (leave-one-donor-out,
4 donors; on-target-significant perturbations). **Metric.** Spearman ρ between a
method's per-target scores and held-out measured reversal; 95% CI from 2,000 bootstrap
draws. In-context evaluations are restricted to held-out donor folds to prevent leakage.

## Leaderboard (v0.1.1)

| Method | Class | Context | ρ | 95% CI | n |
|---|---|---|---|---|---|
| negctrl_incontext | empirical | in-context | +0.685 | [0.674, 0.694] | 15,972 |
| rpe1_empirical | empirical | cross-context | +0.080 | [0.052, 0.109] | 4,736 |
| K562_empirical | empirical | cross-context | -0.035 | [-0.051, -0.018] | 13,888 |
| GEARS_cd4t | model | in-context | +0.076 | [0.044, 0.109] | 3,523 |
| CPA_gwps | model | cross-context | +0.023 | [0.006, 0.039] | 13,888 |
| GEARS_gwps | model | cross-context | -0.028 | [-0.046, -0.012] | 14,092 |
| PDGrapher_A549 | model | cross-context | -0.046 | [-0.077, -0.015] | 3,972 |
| depmap_knn | baseline | in-context | +0.135 | [0.113, 0.157] | 8,444 |
| random_null | baseline | none | -0.000 | [-0.019, 0.020] | 8,548 |
| scFoundation_static_probe | baseline (foundation-model embedding) | in-context | -0.018 | [-0.039, 0.004] | 8,512 |
| magnitude_heuristic | heuristic | none | -0.050 | [-0.065, -0.035] | 15,972 |

Headline findings: (i) a trivial co-dependency kNN baseline (depmap_knn) outperforms all
trained deep models in-context; (ii) a foundation-model embedding linear probe
(scFoundation_static_probe) carries no reversal signal; (iii) cross-context transfer is
near zero for every method — see the double-bottleneck analysis in the manuscript.

## Submit a method

1. Fork this repository and obtain per-target predictions for the benchmark candidate
   set on the CD4T axis (see `benchmark/README.md` and `benchmark/evaluate.py`).
2. Score locally: `python benchmark/evaluate.py --scores your_scores.csv` reproduces
   the ρ and bootstrap CI exactly as reported here.
3. Open a pull request adding your scores file and one leaderboard row; we re-run the
   evaluator to verify and merge.

Evaluation protocol, truth construction, and power analysis: see `benchmark/README.md`.
