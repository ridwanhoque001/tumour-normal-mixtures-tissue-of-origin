"""Run 25 part B: expression-matched controls for the liver-programme neutralisation (plain ensemble)."""
import json, glob, numpy as np
D = [json.load(open(f)) for f in sorted(glob.glob('run25/crc159216_seed*_mech.json'))]
out = {'n_seeds': len(D)}
for K in (50, 100, 200):
    for f in (0.3, 0.5):
        key = f'L{K}_f{f}'; r = {}
        for c in ['full', 'liver_set']:
            v = [d['neutral'][key][c] for d in D]; r[c] = (float(np.mean(v)), float(np.std(v)))
        for c in ['random', 'liver_expr_matched', 'tumour_expr_matched']:
            v = [np.mean(d['neutral'][key][c]) for d in D]; r[c] = (float(np.mean(v)), float(np.std(v)))
            r['reduction_vs_' + c] = float(np.mean([1 - d['neutral'][key]['liver_set'] / np.mean(d['neutral'][key][c]) for d in D]))
        out[key] = r
        print(key, ' | '.join(f"{c} {r[c][0]:.3f}" for c in ['full', 'liver_set', 'random', 'liver_expr_matched', 'tumour_expr_matched']),
              '| reduction vs liver-matched {:.0%}'.format(r['reduction_vs_liver_expr_matched']))
out['liver_rank'] = {K: {'L': float(np.mean([d['liver_rank_L'][str(K)] for d in D])),
                         **{c: float(np.mean([d['liver_rank_ctrl'][str(K)][c] for d in D])) for c in ['random', 'liver_expr_matched', 'tumour_expr_matched']}} for K in (50, 100, 200)}
print('mean GTEx-liver rank of sets', out['liver_rank'])
r = out['L100_f0.3']; out['rule_pass'] = r['reduction_vs_liver_expr_matched'] >= 0.5
print('Pre-stated rule (L100, f=0.3, >= 50% reduction vs liver-expression-matched):', 'MET' if out['rule_pass'] else 'NOT MET')
json.dump(out, open('run25/aggregate_mech25.json', 'w'), indent=1)
