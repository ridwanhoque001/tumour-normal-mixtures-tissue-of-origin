import json,numpy as np,itertools
S=[json.load(open(f'run18/seed{s}.json')) for s in range(5)]
genes=np.array(S[0]['genes']); out={}
for m in ['plain_ens','proposed']:
    tops=[set(genes[np.argsort(-np.array(d['attr'][m]))[:50]]) for d in S]
    jac=[len(a&b)/len(a|b) for a,b in itertools.combinations(tops,2)]
    A=np.mean([np.array(d['attr'][m]) for d in S],0); cons=genes[np.argsort(-A)[:50]]
    spec=np.mean([np.array(d['spec']) for d in S],0); L200=set(genes[np.argsort(-spec)[:200]])
    inL=np.mean([g in L200 for g in cons])
    neu={}
    for k in S[0]['neutral'][m]:
        full=[d['neutral'][m][k]['full'] for d in S]; ls=[d['neutral'][m][k]['liver_set'] for d in S]; rd=[np.mean(d['neutral'][m][k]['random']) for d in S]
        neu[k]=dict(full=(np.mean(full),np.std(full)),liver_set=(np.mean(ls),np.std(ls)),random=(np.mean(rd),np.std(rd)),
                    reduction_vs_random=1-np.mean(ls)/np.mean(rd))
    out[m]=dict(jaccard_median=float(np.median(jac)),jaccard_range=(min(jac),max(jac)),consensus_top20=list(cons[:20]),
                consensus_in_L200=float(inL),neutral=neu,L100_genes=list(genes[np.argsort(-spec)[:100]][:30]))
json.dump(out,open('run18/aggregate.json','w'),indent=1,default=float)
for m,o in out.items():
    print('==',m,'Jaccard median %.2f range %.2f-%.2f'%(o['jaccard_median'],*o['jaccard_range']),'consensus in L200 %.0f%%'%(100*o['consensus_in_L200']))
    print('  top20',' '.join(o['consensus_top20']))
    for k,v in o['neutral'].items(): print('  %s full %.3f±%.3f liverset %.3f±%.3f random %.3f±%.3f red %.0f%%'%(k,*v['full'],*v['liver_set'],*v['random'],100*v['reduction_vs_random']))
print('L100 head', ' '.join(out['plain_ens']['L100_genes']))
