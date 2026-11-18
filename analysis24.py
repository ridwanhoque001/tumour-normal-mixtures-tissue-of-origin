"""Run 24 analyses A (selective prediction with controlled confident errors) and B (composition-gated hybrid); plan RUN24_PLAN.md."""
import json, numpy as np
from scipy.stats import beta
cohs = ['crc50760', 'crc18549', 'crc159216', 'prad126078']; ALPHA_CE = 0.02
def merge(P, iC, iR):
    P = P.copy(); P[:, iC] += P[:, iR]; return np.delete(P, iR, 1)
def cp_upper(k, n, a=0.05): return 1.0 if n == 0 else (1.0 if k >= n else beta.ppf(1 - a, k + 1, n - k))
def pick_t(conf, wrong, grid):
    # smallest t whose CP upper bound of (answered & wrong)/n is <= 2%
    n = len(conf)
    for t in grid:
        if cp_upper(int(np.sum((conf >= t) & wrong)), n) <= ALPHA_CE: return t
    return 1.01
GRID = np.round(np.arange(0.0, 1.0001, 0.005), 3)
res = {'A': {}, 'B': {}, 'curves': {}}
def load(c, s):
    z = np.load(f'run24/{c}_seed{s}.npz', allow_pickle=True); cl = list(z['classes']); iC, iR, iL = cl.index('COAD'), cl.index('READ'), cl.index('LIHC')
    keep = [j for j in range(len(cl)) if j != iR]; iLm = keep.index(iL); iCm = keep.index(iC)
    my = lambda y: np.array([keep.index(iC if v == iR else v) for v in y])
    mm = lambda M: np.delete(np.where(np.arange(M.shape[1]) == iC, M | M[:, [iR]], M), iR, 1)
    return z, (iC, iR), iLm, my, mm
A = {}; Bv = {}
for s in range(5):
    for c in cohs:
        z, ir, iLm, my, mm = load(c, s); sel = z['coh_sel']; lm = mm(z['coh_lmask'])[sel]
        for m in ['ens_mlp', 'proposed', 'ncc_site', 'ncc_contam']:
            P = {k: merge(z[f'{m}__{k}'], *ir) for k in ['cal', 'sim', 'test', 'met500', 'coh']}
            yc, ys, yt = my(z['y_cal']), my(z['y_sim']), my(z['y_test'])
            Pc = P['coh'][sel]
            ent = A.setdefault((m, s), {})
            if c == 'crc50760':
                metm = mm(z['met_mask']); site = z['met_site']
                ent['_cal'] = (P['cal'].max(1), P['cal'].argmax(1) != yc); ent['_sim'] = (P['sim'].max(1), P['sim'].argmax(1) != ys)
                ent['_simbin'] = (z['comp_t__sim'], z['comp_f__sim'], z['comp_t__cal'], z['comp_f__cal'])
                ent['test'] = (P['test'].max(1), P['test'].argmax(1) != yt, z['comp_t__test'], z['comp_f__test'])
                wr = ~metm[np.arange(len(site)), P['met500'].argmax(1)]
                ent['metliver'] = tuple(x[site == 'liver'] for x in (P['met500'].max(1), wr, z['comp_t__met500'], z['comp_f__met500']))
                ent['metother'] = tuple(x[site != 'liver'] for x in (P['met500'].max(1), wr, z['comp_t__met500'], z['comp_f__met500']))
            wr = ~lm[np.arange(len(Pc)), Pc.argmax(1)]
            prev = ent.get('coh', (np.zeros(0), np.zeros(0, bool), np.zeros(0, int), np.zeros(0)))
            ent['coh'] = tuple(np.concatenate([a, b]) for a, b in zip(prev, (Pc.max(1), wr, z['comp_t__coh'][sel], z['comp_f__coh'][sel])))
        # B: gated hybrid
        gate = lambda t, f: (np.array(list(z['sites']))[np.maximum(t, 0)] == 'Liver') & (t >= 0) & (f >= 0.2)
        Pp = {k: merge(z[f'proposed__{k}'], *ir) for k in ['cal', 'test', 'met500', 'coh']}; Pn = {k: merge(z[f'ncc_contam__{k}'], *ir) for k in ['cal', 'test', 'met500', 'coh']}
        Pg = {k: np.where(gate(z[f'comp_t__{k}'], z[f'comp_f__{k}'])[:, None], Pn[k], Pp[k]) for k in Pp}
        yc = my(z['y_cal']); q = np.quantile(1 - Pg['cal'][np.arange(len(yc)), yc], np.ceil((len(yc) + 1) * 0.9) / len(yc), method='higher')
        b = Bv.setdefault(s, {'coh': [], 'n_gate_coh': []})
        pc = Pg['coh'][sel].argmax(1); b['coh'] += list(zip(pc == iLm, lm[np.arange(len(pc)), pc])); b['n_gate_coh'] += list(gate(z['comp_t__coh'], z['comp_f__coh'])[sel])
        if c == 'crc50760':
            yt = my(z['y_test']); metm = mm(z['met_mask']); site = z['met_site']; pm = Pg['met500'].argmax(1); Sm = Pg['met500'] >= 1 - q
            b['tcga_acc'] = float(np.mean(Pg['test'].argmax(1) == yt)); b['met_acc'] = float(np.mean(metm[np.arange(len(pm)), pm]))
            ce = (Sm.sum(1) == 1) & ~metm[np.arange(len(pm)), pm]; b['met_other_ce'] = float(np.mean(ce[site != 'liver'])); b['met_liver_ce'] = float(np.mean(ce[site == 'liver']))
            b['met_liver_acc'] = float(np.mean(metm[np.arange(len(pm)), pm][site == 'liver']))
# ---- A: thresholds and evaluation
def bins(t, f): fb = np.where(f == 0, 0, np.where(f <= 0.2, 1, np.where(f <= 0.4, 2, 3))); return np.where(t < 0, -1, t * 10 + fb)
summ = {}
for (m, s), e in A.items():
    cconf, cwr = e['_cal']; sconf, swr = e['_sim']
    tA0 = pick_t(cconf, cwr, GRID); tA1 = pick_t(np.r_[cconf, sconf], np.r_[cwr, swr], GRID)
    st, sf, ct, cf = e['_simbin']; bpool = np.r_[bins(ct, cf), bins(st, sf)]; conf = np.r_[cconf, sconf]; wr = np.r_[cwr, swr]
    tb = {b_: pick_t(conf[bpool == b_], wr[bpool == b_], GRID) for b_ in np.unique(bpool) if (bpool == b_).sum() >= 100}
    for g in ['coh', 'metliver', 'metother', 'test']:
        cf_, w_, t_, f_ = e[g]
        for v, th in [('A0', np.full(len(cf_), tA0)), ('A1', np.full(len(cf_), tA1)), ('A2', np.array([tb.get(b_, tA1) for b_ in bins(t_, f_)]))]:
            ans = cf_ >= th
            summ.setdefault((m, v, g), []).append([np.mean(ans & w_), np.mean(ans), np.mean(~w_[ans]) if ans.any() else np.nan, float(np.mean(th))])
        # risk-coverage curve
        res['curves'].setdefault(f'{m}|{g}', []).append([[float(np.mean(cf_ >= t)), float(np.mean((cf_ >= t) & w_))] for t in GRID])
for (m, v, g), L in summ.items():
    a = np.nanmean(np.array(L, float), 0); res['A'].setdefault(m, {}).setdefault(v, {})[g] = dict(ce=a[0], answered=a[1], acc_answered=a[2], t=a[3])
for s, b in Bv.items():
    arr = np.array(b['coh']); b['coh_lihc'] = float(arr[:, 0].mean()); b['coh_acc'] = float(arr[:, 1].mean()); b['gated_share'] = float(np.mean(b['n_gate_coh'])); del b['coh'], b['n_gate_coh']
res['B'] = {k: float(np.mean([Bv[s][k] for s in Bv])) for k in Bv[0]}
res['curves'] = {k: np.mean(np.array(v), 0).tolist() for k, v in res['curves'].items()}
json.dump(res, open('run24/analysis.json', 'w'), indent=1)
for m in res['A']:
    for v in res['A'][m]:
        print(m, v, ' | '.join(f"{g}: CE {100*o['ce']:.1f} ans {100*o['answered']:.1f} acc {100*o['acc_answered']:.1f} t {o['t']:.2f}" for g, o in res['A'][m][v].items()))
print('B', {k: round(v, 4) for k, v in res['B'].items()})
