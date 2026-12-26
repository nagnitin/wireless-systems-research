from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import binomtest
d=pd.concat([pd.read_csv(x) for x in sorted(Path('.').glob('run_*.csv'))+[Path('additional.csv')]])
assert len(d)==58800 and not d.isna().any().any()
d['fail']=d.Err1.gt(0).astype(int)+d.Err2.gt(0).astype(int)
d['ber']=(d.Err1+d.Err2)/512
a=d.groupby(['Profile','Wave','Method']).agg(Failed=('fail','sum'),BLER=('fail',lambda x:x.mean()/2),BER=('ber','mean'),MSE=('MSE','mean'),Split=('Choice',lambda x:x.ne(0).mean()))
a['Words']=1200
a.to_csv('all_methods.csv')
print((100*a.BLER.unstack()).round(2))
rng=np.random.default_rng(457)
ix=rng.integers(120,size=(5000,5,120))+np.arange(5)[None,:,None]*120
rows=[]
for key,g in d.groupby(['Profile','Wave']):
    t=g.pivot(index=['Seed','Frame'],columns='Method',values='fail').sort_index()
    assert t.shape==(600,7) and not t.isna().any().any()
    for m in ['CV','Guard','ML','Fixed16','DFT-LS','Pool']:
        v=50*(t[m]-t.PermCV).to_numpy()
        lo,hi=np.quantile(v[ix].mean((1,2)),[.025,.975])
        rows.append([*key,m,v.mean(),lo,hi])
pd.DataFrame(rows,columns=['Profile','Wave','Baseline','Gain_vs_baseline_pp','Low','High']).to_csv('perm_pairs.csv',index=False)
sc=pd.read_csv('screen.csv')
out=[]
for _,row in sc.iterrows():
    for m in ['CV','Guard','PermutationCV']:
        ci=binomtest(int(row[m]),5000).proportion_ci(method='wilson')
        out.append([row.Profile,m,row[m]/5000,ci.low,ci.high])
pd.DataFrame(out,columns=['Profile','Method','Split','Low','High']).to_csv('screen_intervals.csv',index=False)

