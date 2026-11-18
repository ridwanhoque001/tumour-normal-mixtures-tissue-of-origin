"""Answers to the internal review: set composition (referral rates) and patient-cluster bootstrap CIs, from run 20 outputs."""
import json, numpy as np
cohs = ['crc50760', 'crc18549', 'crc159216', 'prad126078']; models = ['ens_mlp', 'proposed', 'ncc_site']
D = {(c, s): json.load(open(f'run20/{c}_seed{s}.json')) for c in cohs for s in range(5)}
out = {'sets': {}, 'boot': {}}
def per_sample(c, m, part, key):
    return np.mean([np.array(D[(c, s)]['models'][m][part][key], float) for s in range(5)], 0)
site = np.array(D[('crc50760', 0)]['met500_site']); lv = site == 'liver'
groups = {'liver_cohorts': None, 'met500_liver': lv, 'met500_other': ~lv, 'tcga': 'test'}
for m in models:
    out['sets'][m] = {}
    for g, mk in groups.items():
        rates = []
        for s in range(5):
            if g == 'liver_cohorts':
                sz = np.concatenate([D[(c, s)]['models'][m]['coh']['size'] for c in cohs]); co = np.concatenate([D[(c, s)]['models'][m]['coh']['correct'] for c in cohs])
            else:
                part = 'test' if g == 'tcga' else 'met500'; d = D[('crc50760', s)]['models'][m][part]
                sz = np.array(d['size']); co = np.array(d['correct'])
                if g != 'tcga': sz, co = sz[mk], co[mk]
            sz = np.array(sz); co = np.array(co).astype(bool)
            rates.append([np.mean(sz == 0), np.mean((sz == 1) & co), np.mean((sz == 1) & ~co), np.mean(sz >= 2)])
        out['sets'][m][g] = dict(zip(['empty_referral', 'single_correct', 'single_wrong', 'multi'], np.mean(rates, 0).round(4).tolist()))
rng = np.random.default_rng(0)
def boot(vals_a, vals_b, clusters, B=10000):
    u, inv = np.unique(clusters, return_inverse=True); d = vals_b - vals_a
    S = np.bincount(inv, d); N = np.bincount(inv)
    idx = rng.integers(0, len(u), (B, len(u))); est = S[idx].sum(1) / N[idx].sum(1)
    return float(d.mean()), float(np.percentile(est, 2.5)), float(np.percentile(est, 97.5))
for a, b in [('ens_mlp', 'proposed'), ('ncc_site', 'proposed')]:
    res = {}
    for key in ['lihc', 'correct', 'conf_err']:
        va = np.concatenate([per_sample(c, a, 'coh', key) for c in cohs]); vb = np.concatenate([per_sample(c, b, 'coh', key) for c in cohs])
        cl = np.concatenate([[f'{c}:{p}' for p in D[(c, 0)]['cohort']['patients']] for c in cohs])
        res['liver_cohorts_' + key] = boot(va, vb, cl)
        for g, mk in [('met500_liver', lv), ('met500_all', np.ones(len(site), bool))]:
            va = per_sample('crc50760', a, 'met500', key)[mk]; vb = per_sample('crc50760', b, 'met500', key)[mk]
            res[g + '_' + key] = boot(va, vb, np.arange(mk.sum()))
    va = np.concatenate([np.array(D[('crc50760', s)]['models'][a]['test']['correct'], float) for s in range(5)]); vb = np.concatenate([np.array(D[('crc50760', s)]['models'][b]['test']['correct'], float) for s in range(5)])
    res['tcga_correct'] = boot(va, vb, np.concatenate([[f'{s}:{i}' for i in range(len(D[('crc50760', s)]['models'][a]['test']['correct']))] for s in range(5)]))
    out['boot'][f'{b}_minus_{a}'] = res
json.dump(out, open('review_analysis.json', 'w'), indent=1)
for m, g in out['sets'].items(): print(m, g)
for k, r in out['boot'].items():
    print(k); [print('  ', kk, ' '.join(f'{100*x:.1f}' for x in v)) for kk, v in r.items()]
