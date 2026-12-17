"""Patient-level paired bootstrap (B = 10,000) on run 25: per-sample values averaged over seeds first, as analysis_review.py."""
import json, numpy as np
from cp_lib import qhat
cohs = ['crc50760', 'crc18549', 'crc159216', 'prad126078']; S = range(5)
def per(c, s, m):
    z = np.load(f'run25/{c}_seed{s}.npz', allow_pickle=True); cl = list(z['classes']); iC, iR, iL = cl.index('COAD'), cl.index('READ'), cl.index('LIHC')
    keep = [j for j in range(len(cl)) if j != iR]; iLm = keep.index(iL)
    mg = lambda P: np.delete(np.where(np.arange(P.shape[1]) == iC, P + P[:, [iR]], P), iR, 1)
    mm = lambda M: np.delete(np.where(np.arange(M.shape[1]) == iC, M | M[:, [iR]], M), iR, 1)
    my = lambda y: np.array([keep.index(iC if v == iR else v) for v in y])
    Pc = mg(z[f'{m}__cal']); yc = my(z['y_cal']); q = qhat(1 - Pc[np.arange(len(yc)), yc], 0.10)
    def st(P, L):
        pc = P.argmax(1); corr = L[np.arange(len(pc)), pc]; n1 = (P >= 1 - q).sum(1)
        return dict(lihc=(pc == iLm).astype(float), correct=corr.astype(float), ce=((n1 == 1) & ~corr).astype(float))
    sel = z['coh_sel']; out = {'coh': st(mg(z[f'{m}__coh'])[sel], mm(z['coh_lmask'])[sel])}
    if c == 'crc50760':
        yt = my(z['y_test']); Pt = mg(z[f'{m}__test']); Lt = np.zeros_like(Pt, bool); Lt[np.arange(len(yt)), yt] = True
        out['met'] = st(mg(z[f'{m}__met500']), mm(z['met_mask'])); out['test'] = st(Pt, Lt); out['site'] = z['met_site']
    return out
rng = np.random.default_rng(0)
def boot(a, b, cl, B=10000):
    u, inv = np.unique(cl, return_inverse=True); d = b - a; Ssum = np.bincount(inv, d); N = np.bincount(inv)
    idx = rng.integers(0, len(u), (B, len(u))); est = Ssum[idx].sum(1) / N[idx].sum(1)
    return [float(100 * d.mean()), float(100 * np.percentile(est, 2.5)), float(100 * np.percentile(est, 97.5)),
            float(max(1 / B, 2 * min(np.mean(est <= 0), np.mean(est >= 0))))]
M = {m: {(c, s): per(c, s, m) for c in cohs for s in S} for m in ['ens_mlp', 'proposed', 'ncc_site']}
pats = {}
for c in cohs:
    import pandas as pd
    lm = pd.read_csv(f'data_locked14/{c}_meta.csv', dtype=str); lm = lm[(lm['kind'] == 'met') & (lm['site'].str.lower() == 'liver')]
    pats[c] = [f'{c}:{p}' for p in lm['patient']]
out = {}
for a in ['ens_mlp', 'ncc_site']:
    r = {}
    for k in ['lihc', 'correct', 'ce']:
        va = np.concatenate([np.mean([M[a][(c, s)]['coh'][k] for s in S], 0) for c in cohs]); vb = np.concatenate([np.mean([M['proposed'][(c, s)]['coh'][k] for s in S], 0) for c in cohs])
        cl = np.concatenate([pats[c] for c in cohs]); assert len(cl) == len(va)
        r['liver_cohorts_' + k] = boot(va, vb, cl)
        lv = M[a][('crc50760', 0)]['site'] == 'liver'
        for g, mk in [('met500_liver', lv), ('met500_all', np.ones(len(lv), bool)), ('met500_other', ~lv)]:
            va = np.mean([M[a][('crc50760', s)]['met'][k] for s in S], 0)[mk]; vb = np.mean([M['proposed'][('crc50760', s)]['met'][k] for s in S], 0)[mk]
            r[g + '_' + k] = boot(va, vb, np.arange(mk.sum()))
        va = np.concatenate([M[a][('crc50760', s)]['test'][k] for s in S]); vb = np.concatenate([M['proposed'][('crc50760', s)]['test'][k] for s in S])
        r['tcga_' + k] = boot(va, vb, np.concatenate([[f'{s}:{i}' for i in range(len(M[a][('crc50760', s)]['test'][k]))] for s in S]))
    out[f'proposed_minus_{a}'] = r
json.dump(out, open('run25/boot25.json', 'w'), indent=1)
for k, r in out.items():
    print(k); [print('  ', kk, ' '.join(f'{x:.1f}' for x in v[:3]), 'P', v[3]) for kk, v in r.items()]
