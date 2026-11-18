import json, numpy as np, sys
RUN = sys.argv[1] if len(sys.argv) > 1 else "run21"
cohs = ['crc50760', 'crc18549', 'crc159216', 'prad126078']
models = ['ens_mlp', 'proposed', 'ncc_site', 'hybrid']; V = ['C0', 'C1', 'C2', 'C3']
D = {(c, s): json.load(open(f'{RUN}/{c}_seed{s}.json')) for c in cohs for s in range(5)}
site = np.array(D[('crc50760', 0)]['met500_site']); lv = site == 'liver'
st = lambda x: (float(np.mean(x)), float(np.std(x)))
out = {}
for m in models:
    out[m] = {}
    for v in V:
        o = {}
        for met in ['cover', 'size', 'conf_err']:
            o['coh_' + met] = st([np.mean(sum([D[(c, s)]['models'][m]['coh'][v][met] for c in cohs], [])) for s in range(5)])
            o['test_' + met] = st([np.mean(D[('crc50760', s)]['models'][m]['test'][v][met]) for s in range(5)])
            o['metliver_' + met] = st([np.mean(np.array(D[('crc50760', s)]['models'][m]['met500'][v][met])[lv]) for s in range(5)])
            o['metother_' + met] = st([np.mean(np.array(D[('crc50760', s)]['models'][m]['met500'][v][met])[~lv]) for s in range(5)])
        out[m][v] = o
comp = {k: st([D[(c, s)][k][0] if isinstance(D[(c, s)][k], list) else D[(c, s)][k] for c in cohs for s in range(5)]) for k in ['comp_sim_true', 'comp_sim_tissue_acc', 'comp_coh_liver_frac']}
out['composition'] = comp
json.dump(out, open(f'{RUN}/aggregate.json', 'w'), indent=1)
print('composition', comp)
for m in models:
    for v in V:
        o = out[m][v]
        print(f'{m:9s} {v} ' + ' | '.join(f"{g}: cov {o[g+'_cover'][0]:.3f} size {o[g+'_size'][0]:.2f} CE {o[g+'_conf_err'][0]*100:.1f}" for g in ['coh', 'metliver', 'metother', 'test']))
p = out['proposed']['C3']
ok = all(p[g + '_cover'][0] >= 0.85 and p[g + '_size'][0] <= 6.9 for g in ['coh', 'metliver', 'metother'])
print('PASS rule (proposed C3):', ok)
