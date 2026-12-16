# scRevert

Cell-type-selective counterfactual intervention design, and a leakage-proof benchmark
for signature-reversal ranking of genetic interventions.

**Live leaderboard**: <https://ming1899.github.io/scRevert/> (submission instructions inside)

## Contents
- `benchmark/` — the reversal-ranking benchmark: `evaluate.py` (standalone evaluator),
  `leaderboard.csv` (current entries), `data/` (evaluation cache + disease signature).
  Run `python benchmark/evaluate.py your_preds.pkl --name your_method` to add an entry;
  the expected pickle format is documented in `benchmark/README.md`.
- `package/` — the `screvert` Python package (leakage-proof splits, metrics, baselines).
- `figures/` — main figures from the companion manuscripts.

## Companion manuscripts
1. **Benchmark paper**: a leakage-proof, power-adequate benchmark for reversal-ranking of
   perturbations, quantifying two orthogonal bottlenecks (context transfer and model
   compression) across GEARS, CPA and PDGrapher on primary CD4 T-cell Perturb-seq.
2. **scRevert paper**: multi-objective intervention design (disease reversal D, healthy-cell
   protection T, cost C, uncertainty U) on the same infrastructure.

## Data sources
Primary CD4 T-cell genome-wide Perturb-seq (Marson lab, 2025/2026); Replogle et al. 2022
(K562/RPE1); DepMap 26Q3 common essentials; Th2/Th1 polarization signature from Ota et al. 2021.

## License
MIT (code). Benchmark data derive from public sources as cited; see `benchmark/README.md`.
