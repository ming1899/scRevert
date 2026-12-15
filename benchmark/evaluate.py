#!/usr/bin/env python3
"""
scRevert cross-context benchmark evaluator (CD4T Th2-reversal LODO task).

Input: a predictions pickle with keys
    genes : list[str]   gene symbols of the model's output axis (columns of P)
    perts : list[str]   gene symbols of predicted perturbations (rows of P)
    P     : ndarray (n_perts, n_genes) predicted expression delta per perturbation
Protocol:
    Task     - rank CD4-T knockout candidates by predicted reversal of the
               Th2_vs_Th1 (Ota 2021) polarization signature.
    Truth    - measured KD log2FC projected onto -signature, averaged over the
               3 donor pairs containing the held-out donor (4-fold LODO);
               candidates restricted to ontarget_significant KDs (3,993 keys
               = target|condition over Rest/Stim8hr/Stim48hr).
    Score    - reversal score per target = cos(P[target], -signature) restricted
               to model axis ∩ signature (unit-normed), also raw dot product.
    Metric   - pooled Spearman rho over all candidate x fold rows; 95% CI by
               2000x bootstrap.
Usage:
    python evaluate.py preds.pkl --name MyModel [--out leaderboard_row.csv]
"""
import argparse, pickle
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from pathlib import Path

DATA = Path(__file__).resolve().parent / 'data'
DONORS = ['CE0006864', 'CE0008162', 'CE0008678', 'CE0010866']

def load_truth():
    S = pickle.load(open(DATA / 'cd4t_S_cache.pkl', 'rb'))
    piv = S.pivot_table(index='key', columns='pair', values='rev')
    k2t = S.drop_duplicates('key').set_index('key')['target']
    rows = []
    for d in DONORS:
        test = [p for p in piv.columns if d in (p.split('_')[0], p.split('_')[1])]
        train = [p for p in piv.columns if p not in test]
        df = pd.DataFrame({'key': piv.index.values,
                           'truth': piv[test].mean(1).values,
                           'negctrl': piv[train].mean(1).values,
                           'fold': d})
        df['target'] = k2t.reindex(df['key']).values
        rows.append(df)
    return pd.concat(rows).reset_index(drop=True)

def load_signature():
    s = pd.read_csv(DATA / 'th2_th1_signature_ota2021.csv')
    s = s.drop_duplicates('variable').set_index('variable')['zscore']
    return s[np.isfinite(s)]

def model_scores(preds, sig):
    genes = np.array(preds['genes']); P = np.asarray(preds['P'])
    ax = genes[np.isin(genes, sig.index)]
    sv = sig[ax].values; sv = sv / np.linalg.norm(sv)
    idx = np.array([np.where(genes == g)[0][0] for g in ax])
    Pd = P[:, idx]
    dn = np.linalg.norm(Pd, axis=1); dn[dn == 0] = np.nan
    return pd.DataFrame({'target': preds['perts'],
                         'score_cos': -(Pd @ sv) / dn,
                         'score_raw': -(Pd @ sv)}), len(ax)

def boot(x, y, n=2000, seed=0):
    rng = np.random.default_rng(seed); idx = np.arange(len(x)); out = []
    for _ in range(n):
        b = rng.choice(idx, len(idx), replace=True)
        out.append(spearmanr(x[b], y[b]).statistic)
    return np.percentile(out, [2.5, 97.5])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('preds'); ap.add_argument('--name', default='model')
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    preds = pickle.load(open(a.preds, 'rb'))
    E = load_truth(); sig = load_signature()
    sc, n_ax = model_scores(preds, sig)
    M = E.merge(sc, on='target', how='inner').dropna(subset=['truth', 'score_cos'])
    print(f'axis ∩ signature genes: {n_ax}')
    print(f'n = {len(M)} rows | {M["target"].nunique()} targets')
    out = []
    for col in ['score_cos', 'score_raw']:
        r = spearmanr(M[col], M['truth']).statistic
        ci = boot(M[col].values, M['truth'].values)
        print(f'{a.name} {col}: rho = {r:+.3f}  95%CI [{ci[0]:+.3f}, {ci[1]:+.3f}]')
        out.append({'method': a.name, 'scoring': col, 'n': len(M),
                    'n_targets': M['target'].nunique(), 'rho': r, 'lo': ci[0], 'hi': ci[1]})
    r = spearmanr(M['negctrl'], M['truth']).statistic
    print(f'negctrl on same subset: rho = {r:+.3f}')
    if a.out:
        pd.DataFrame(out).to_csv(a.out, index=False)

if __name__ == '__main__':
    main()
