import json,numpy as np,glob
cohs=['crc50760','crc18549','crc159216','crc131418','prad126078']
models=['ens_mlp','normcls','ncc','ncc_contam','admix_generic','proposed']
R={}
for c in cohs:
    for s in range(5):
        d=json.load(open(f'run19/{c}_seed{s}.json')); R[(c,s)]=d
out={'per_cohort':{},'pooled_crc':{},'pooled_all':{},'tcga':{},'met500':{}}
for m in models:
    out['tcga'][m]=[np.mean([R[(c,t)]['models'][m]['acc_test'] for c in cohs]) for t in range(5)]
    out['met500'][m]=dict(liver_acc=[R[('crc50760',s)]['models'][m]['met500_liver_acc'] for s in range(5)],
                          liver_lihc=[R[('crc50760',s)]['models'][m]['met500_liver_lihc'] for s in range(5)],
                          all_acc=[R[('crc50760',s)]['models'][m]['met500_acc'] for s in range(5)])
    for c in cohs:
        out['per_cohort'].setdefault(c,{})[m]=dict(n=len(R[(c,0)]['models'][m]['coh_lihc']),
            lihc=[np.mean(R[(c,s)]['models'][m]['coh_lihc']) for s in range(5)],
            acc=[np.mean(R[(c,s)]['models'][m]['coh_correct']) for s in range(5)])
    for key,cs in [('pooled_crc',cohs[:4]),('pooled_all',cohs)]:
        L=[np.mean(sum([R[(c,s)]['models'][m]['coh_lihc'] for c in cs],[])) for s in range(5)]
        A=[np.mean(sum([R[(c,s)]['models'][m]['coh_correct'] for c in cs],[])) for s in range(5)]
        out[key][m]=dict(lihc=L,acc=A)
json.dump(out,open('run19/aggregate.json','w'),indent=1,default=float)
f=lambda x:'%.3f±%.3f'%(np.mean(x),np.std(x))
print('n per cohort',{c:out['per_cohort'][c]['ens_mlp']['n'] for c in cohs})
print('%-14s %-14s %-14s %-14s %-14s %-14s %-14s'%('model','TCGA acc','pool LIHC','pool acc','M500 liv acc','M500 liv LIHC','M500 all'))
for m in models:
    print('%-14s %-14s %-14s %-14s %-14s %-14s %-14s'%(m,f(out['tcga'][m]),f(out['pooled_all'][m]['lihc']),f(out['pooled_all'][m]['acc']),f(out['met500'][m]['liver_acc']),f(out['met500'][m]['liver_lihc']),f(out['met500'][m]['all_acc'])))
for c in cohs:
    print(c,' '.join('%s %.2f/%.2f'%(m,np.mean(out['per_cohort'][c][m]['lihc']),np.mean(out['per_cohort'][c][m]['acc'])) for m in models))
