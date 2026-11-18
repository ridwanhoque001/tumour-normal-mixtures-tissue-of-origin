import json,glob,numpy as np
A=[json.load(open(f)) for f in sorted(glob.glob('run17/seed?.json'))]
B=[json.load(open(f)) for f in sorted(glob.glob('run17/abl_seed?.json'))]
print('seeds',len(A),len(B))
F=['0.0','0.1','0.2','0.3','0.4','0.5','0.6','0.7']
def m(D,nm,pool,k):
    return [np.mean([d['grid'][nm][pool][f][k] for d in D]) for f in F]
for nm in ['plain_ens','admix_generic','proposed']:
    print(nm,'false_lihc liver',np.round(m(A,nm,'Liver','false_lihc'),3))
    print(nm,'conf_err_nonl liver',np.round(m(A,nm,'Liver','conf_err_nonl'),3))
for pool in ['Spleen','Lung','Muscle']:
    print('plain',pool,np.round(m(A,'plain_ens',pool,'false_lihc'),3))
for nm in ['plain_ens','admix_generic','proposed']:
    for f in ['0.3','0.5']:
        mk=[d['impute'][nm][f]['markers'] for d in A]
        rd=[np.mean([v for k,v in d['impute'][nm][f].items() if k!='markers']) for d in A]
        full=[d['grid'][nm]['Liver'][f]['false_lihc'] for d in A]
        print(nm,f,'full',round(np.mean(full),3),'markers imputed',round(np.mean(mk),3),'random imputed',round(np.mean(rd),3),'reduction vs random',round(1-np.mean(mk)/max(np.mean(rd),1e-9),3))
for nm in ['plain_ens','proposed']:
    print('RETRAIN no markers',nm,np.round(m(B,nm,'Liver','false_lihc'),3))
print('n markers in input',A[0]['n_markers'], [len(d['markers_in_input']) for d in A])
