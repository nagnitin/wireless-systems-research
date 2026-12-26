import pandas as pd, numpy as np
d=pd.concat([pd.read_csv(f'{j}_{s}.csv.gz') for j in ['array','stress'] for s in range(601,604)],ignore_index=True)
k=list(d.columns[:8]); ids=k+['Seed','Frame']
d=d.sort_values(ids)
assert len(d)==28800 and not d.duplicated(ids).any() and np.isfinite(d.select_dtypes('number')).all().all()
assert d.Cut.isin([0,8,12,16,20]).all() and d.Frame.between(0,39).all() and d.Raw.between(0,1024).all()
assert d[['E1','E2']].isin(range(257)).all().all()
x=d.query("R==4 and Channel=='Step' and dB==8 and Method in ['CV','ML'] and Iteration==1")
assert len(x)==960 and x.iloc[:480,1:-2].reset_index(drop=True).equals(x.iloc[480:,1:-2].reset_index(drop=True))
assert d.groupby(k[:6]+['Seed','Frame'])[['Cut','MSE']].nunique().max().max()==1
d['Failed']=(d[['E1','E2']]>0).sum(axis=1)
d['BER']=(d.E1+d.E2)/512;d['BLER']=d.Failed/2;d['Split']=1.*(d.Cut>0);d['RawBER']=d.Raw/1024
g=d.groupby(k)
assert len(g)==240 and (g.size()==120).all()
s=g[['BER','BLER','Split','MSE','RawBER']].mean().join(g.Failed.sum()).join(g[['Fit_us','Receiver_us']].median())
s['Words']=240
s.to_csv('summary.csv')
ix=(np.random.default_rng(317).integers(40,size=(5000,3,40))+np.arange(3)[None,:,None]*40).reshape(5000,-1)
counts=np.array([np.bincount(row,minlength=120) for row in ix],float)/120
keys=k[:5]+['Wave'];rows=[]
for key,z in d.groupby(keys):
 a={m+str(i):t.sort_values(['Seed','Frame'])[['BLER','BER','Split']].values for (m,i),t in z.groupby(['Method','Iteration'])}
 for m in a:
    if m=='CV1':continue
    v=100*(a[m]-a['CV1'])
    rows.append([*key,m,*np.stack([v.mean(0),*np.percentile(counts@v,[2.5,97.5],axis=0)],1).flatten()])
t=pd.DataFrame(rows,columns=keys+['Minus_CV1']+[u+j for u in ['BLER','BER','Split'] for j in ['_pp','_lo','_hi']])
t.to_csv('paired.csv',index=False)
print('PASS: 28,800 rows, 240 cells, 480 matched control pairs')
print(t.query("Wave=='SC-FDE' and Minus_CV1=='CV4'").iloc[:,3:10].round(2).to_string(index=False))
print(s.reset_index().query("Wave=='SC-FDE' and dB==8 and Iteration in [1,4]")[['R','Power','Channel','Method','Iteration','Failed','Split']].round(2).to_string(index=False))
