import json,numpy as np
cohs=['crc50760','crc18549','crc159216','prad126078']; models=['ens_mlp','proposed','ncc','ncc_contam','ncc_site','hybrid']
D={(c,s):json.load(open(f'run20/{c}_seed{s}.json')) for c in cohs for s in range(5)}
out={}
def st(x): return (float(np.mean(x)),float(np.std(x)))
for m in models:
    o={}
    for met in ['correct','lihc','conf_err','cover','size']:
        o['coh_'+met]=st([np.mean(sum([D[(c,s)]['models'][m]['coh'][met] for c in cohs],[])) for s in range(5)])
        o['test_'+met]=st([np.mean(D[('crc50760',s)]['models'][m]['test'][met]) for s in range(5)])
        o['met_'+met]=st([np.mean(D[('crc50760',s)]['models'][m]['met500'][met]) for s in range(5)])
        site=np.array(D[('crc50760',0)]['met500_site']); lv=site=='liver'
        o['metliver_'+met]=st([np.mean(np.array(D[('crc50760',s)]['models'][m]['met500'][met])[lv]) for s in range(5)])
        o['metnonliver_'+met]=st([np.mean(np.array(D[('crc50760',s)]['models'][m]['met500'][met])[~lv]) for s in range(5)])
    out[m]=o
json.dump(out,open('run20/aggregate.json','w'),indent=1)
cols=[('test_correct','TCGA acc'),('test_conf_err','TCGA CE'),('coh_correct','LivCoh acc'),('coh_lihc','LivCoh LIHC'),('coh_conf_err','LivCoh CE'),('coh_cover','LivCoh cov'),('coh_size','LivCoh size'),('metliver_correct','M5liv acc'),('metliver_conf_err','M5liv CE'),('metnonliver_correct','M5non acc'),('metnonliver_conf_err','M5non CE'),('met_correct','M5 acc'),('met_cover','M5 cov')]
print('%-11s'%'model'+''.join('%13s'%n for _,n in cols))
for m in models: print('%-11s'%m+''.join('%7.3f±%.3f'%out[m][k] for k,_ in cols))
