"""Run 25 aggregate: every Table 2 / coverage number from the saved probabilities (RUN25_PLAN.md, part A).
Standard 90% LAC sets calibrated on TCGA calibration patients, COAD and READ merged (as run 24, variant C0).
Liver cohorts are pooled over the four cohorts within each seed; MET500 and TCGA come from the crc50760 job of each seed
(as in run 24). Reported: mean and SD over seeds, plus each seed value."""
import json, sys, numpy as np
from cp_lib import qhat
RUN = sys.argv[1] if len(sys.argv) > 1 else "run25"
cohs = ['crc50760', 'crc18549', 'crc159216', 'prad126078']
MODELS = ['ens_mlp', 'ncc', 'ncc_contam', 'ncc_site', 'proposed', 'hybrid']
SEEDS = [s for s in range(5) if all(__import__('os').path.exists(f'{RUN}/{c}_seed{s}.npz') for c in cohs)]

def load(c, s):
    z = np.load(f'{RUN}/{c}_seed{s}.npz', allow_pickle=True); cl = list(z['classes'])
    iC, iR, iL = cl.index('COAD'), cl.index('READ'), cl.index('LIHC'); keep = [j for j in range(len(cl)) if j != iR]
    mg = lambda P: np.delete(np.where(np.arange(P.shape[1]) == iC, P + P[:, [iR]], P), iR, 1)
    mm = lambda M: np.delete(np.where(np.arange(M.shape[1]) == iC, M | M[:, [iR]], M), iR, 1)
    my = lambda y: np.array([keep.index(iC if v == iR else v) for v in y])
    return z, mg, mm, my, keep.index(iL)

def setstats(P, Lm, q, iL):
    S = P >= 1 - q; pc = P.argmax(1); corr = Lm[np.arange(len(pc)), pc]; n1 = S.sum(1)
    cover = (S & Lm).any(1)
    return dict(acc=corr.mean(), false_lihc=np.mean(pc == iL), cover=cover.mean(), empty=np.mean(n1 == 0),
                single_correct=np.mean((n1 == 1) & cover), single_wrong=np.mean((n1 == 1) & ~cover),
                multi=np.mean(n1 >= 2), multi_covered=np.mean((n1 >= 2) & cover), ce=np.mean((n1 == 1) & ~corr), size=n1.mean())

per = {m: {} for m in MODELS}
for s in SEEDS:
    for m in MODELS:
        pooled = {'P': [], 'L': []}
        for c in cohs:
            z, mg, mm, my, iL = load(c, s)
            Pc = mg(z[f'{m}__cal']); yc = my(z['y_cal']); q = qhat(1 - Pc[np.arange(len(yc)), yc], 0.10)
            sel = z['coh_sel']; pooled['P'].append((mg(z[f'{m}__coh'])[sel], q)); pooled['L'].append(mm(z['coh_lmask'])[sel])
            if c == 'crc50760':
                yt = my(z['y_test']); Pt = mg(z[f'{m}__test']); Lt = np.zeros_like(Pt, bool); Lt[np.arange(len(yt)), yt] = True
                Pm = mg(z[f'{m}__met500']); Lmm = mm(z['met_mask']); lv = z['met_site'] == 'liver'
                r = {'tcga': setstats(Pt, Lt, q, iL), 'metliver': setstats(Pm[lv], Lmm[lv], q, iL), 'metother': setstats(Pm[~lv], Lmm[~lv], q, iL),
                     'met500_all': setstats(Pm, Lmm, q, iL)}
        # pooled liver cohorts: each cohort job has its own q (own gene universe), so stats are computed per cohort and pooled by count
        parts = [setstats(P, L, q, iL) for (P, q), L in zip(pooled['P'], pooled['L'])]; ns = np.array([len(L) for L in pooled['L']])
        r['liver_cohorts'] = {k: float(np.sum([p[k] * n for p, n in zip(parts, ns)]) / ns.sum()) for k in parts[0]}
        r['liver_cohorts_n'] = int(ns.sum())
        per[m][s] = r

out = {'seeds': SEEDS, 'models': {}}
for m in MODELS:
    out['models'][m] = {}
    for g in ['tcga', 'liver_cohorts', 'metliver', 'metother', 'met500_all']:
        out['models'][m][g] = {k: {'mean': float(np.mean([per[m][s][g][k] for s in SEEDS])), 'sd': float(np.std([per[m][s][g][k] for s in SEEDS])),
                                   'seeds': [float(per[m][s][g][k]) for s in SEEDS]} for k in per[m][SEEDS[0]][g]}
out['liver_cohorts_n'] = per['proposed'][SEEDS[0]]['liver_cohorts_n']
json.dump(out, open(f'{RUN}/aggregate25.json', 'w'), indent=1)
f = lambda m, g, k: 100 * out['models'][m][g][k]['mean']
print('seeds', SEEDS, 'liver-cohort n', out['liver_cohorts_n'])
print('model       TCGAacc TCGAce LIVacc  falseLIHC LIVce  cover  M500Lacc M500Lce M500Oacc M500Oce')
for m in MODELS:
    print(f"{m:11s} " + "  ".join(f"{v:6.1f}" for v in [f(m, 'tcga', 'acc'), f(m, 'tcga', 'ce'), f(m, 'liver_cohorts', 'acc'), f(m, 'liver_cohorts', 'false_lihc'),
          f(m, 'liver_cohorts', 'ce'), f(m, 'liver_cohorts', 'cover'), f(m, 'metliver', 'acc'), f(m, 'metliver', 'ce'), f(m, 'metother', 'acc'), f(m, 'metother', 'ce')]))
for m in ['proposed', 'ens_mlp', 'ncc_site']:
    for g in ['liver_cohorts', 'metliver', 'metother', 'tcga']:
        print(m, g, ' '.join(f"{k} {f(m, g, k):.1f}" for k in ['cover', 'empty', 'single_correct', 'single_wrong', 'multi', 'multi_covered']))
