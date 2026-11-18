import json, numpy as np, collections
D = [json.load(open(f'run23/aurora_seed{s}.json')) for s in range(5)]
site = np.array(D[0]['met500_site']); ln = site == 'lymph_node'; lv = site == 'liver'
out = {}
print('== A: lymph node')
for m in ['ens_mlp', 'proposed', 'proposed_ln']:
    r = {}
    for g, mk in [('M500_LN', ln), ('M500_liver', lv), ('M500_all', np.ones(len(site), bool))]:
        for k in ['cover', 'conf_err', 'size']:
            r[g + '_' + k] = float(np.mean([np.mean(np.array(d['models'][m]['met500']['C0'][k])[mk]) for d in D]))
        r[g + '_acc'] = float(np.mean([np.mean(np.array(d['models'][m]['met500']['correct'])[mk]) for d in D]))
    cs = np.array(D[0]['cohort']['sites']); al = cs == 'lymph node'
    r['AUR_LN_acc'] = float(np.mean([np.mean(np.array(d['models'][m]['coh']['correct'])[al]) for d in D]))
    r['AUR_LN_cover'] = float(np.mean([np.mean(np.array(d['models'][m]['coh']['C0']['cover'])[al]) for d in D]))
    r['AUR_LN_ce'] = float(np.mean([np.mean(np.array(d['models'][m]['coh']['C0']['conf_err'])[al]) for d in D]))
    r['TCGA_acc'] = float(np.mean([np.mean(d['models'][m]['test']['correct']) for d in D]))
    out[m] = r
    print(m, {k: round(v, 3) for k, v in r.items()})
est = collections.Counter(np.concatenate([np.array(d['comp_met500_tissue'])[ln] for d in D]))
print('MET500 LN estimated background (all seeds):', est.most_common(5))
out['ln_est_share'] = est['Lymph node'] / sum(est.values())
p, q = out['proposed'], out['proposed_ln']
helps = ((q['M500_LN_cover'] - p['M500_LN_cover'] >= 0.05) or (q['M500_LN_conf_err'] <= 0.5 * p['M500_LN_conf_err'])) and \
        (q['M500_LN_acc'] >= p['M500_LN_acc'] - 0.02) and (q['TCGA_acc'] >= p['TCGA_acc'] - 0.01) and (q['M500_liver_acc'] >= p['M500_liver_acc'] - 0.01)
print('A rule (LN helps):', helps); out['A_helps'] = bool(helps)
print('== B: twins')
rng = np.random.default_rng(0)
for m in ['ens_mlp', 'proposed', 'proposed_ln']:
    T = collections.defaultdict(lambda: collections.defaultdict(list))
    for d in D:
        for t in d['twins']:
            if t['model'] == m:
                for k in ['p_prim', 'p_twin', 'p_met', 'cov_prim', 'cov_twin', 'cov_met']: T[t['patient']][k].append(t[k])
    pats = sorted(T); A = {k: np.array([np.mean(T[p_][k]) for p_ in pats]) for k in ['p_prim', 'p_twin', 'p_met', 'cov_prim', 'cov_twin', 'cov_met']}
    dp = A['p_twin'] - A['p_met']; dc = A['cov_twin'] - A['cov_met']
    bs = [np.mean(dp[rng.integers(0, len(dp), len(dp))]) for _ in range(10000)]; bc = [np.mean(dc[rng.integers(0, len(dc), len(dc))]) for _ in range(10000)]
    o = {k: float(v.mean()) for k, v in A.items()}; o.update(n_pat=len(pats), dp=float(dp.mean()), dp_ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
        dc=float(dc.mean()), dc_ci=[float(np.percentile(bc, 2.5)), float(np.percentile(bc, 97.5))])
    out['twin_' + m] = o
    print(m, {k: (np.round(v, 3) if not isinstance(v, list) else np.round(v, 3).tolist()) for k, v in o.items()})
o = out['twin_proposed']
verdict = 'intrinsic' if (o['dc'] >= 0.15 and o['dp'] >= 0.10 and o['dp_ci'][0] > 0) else ('composition' if (abs(o['dc']) < 0.05 and abs(o['dp']) < 0.05) else 'mixed')
print('B verdict (proposed):', verdict); out['B_verdict'] = verdict
# by site, proposed
T = collections.defaultdict(lambda: collections.defaultdict(list))
for d in D:
    for t in d['twins']:
        if t['model'] == 'proposed': T[t['tissue']]['dp'].append(t['p_twin'] - t['p_met']); T[t['tissue']]['dc'].append(t['cov_twin'] - t['cov_met'])
out['twin_by_tissue'] = {k: {'dp': float(np.mean(v['dp'])), 'dc': float(np.mean(v['dc'])), 'n': len(v['dp']) // 5} for k, v in T.items()}
print(out['twin_by_tissue'])
json.dump(out, open('run23/aggregate.json', 'w'), indent=1)
