import numpy as np,pandas as pd
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
d=pd.concat([pd.read_csv(f'run_{s}_8.csv') for s in range(501,506)])
k=['Profile','Wave','Method']; ids=['Seed','Frame']
assert len(d)==42000 and not d.duplicated(k+ids).any() and d.dB.eq(8).all()
assert d.groupby(k+['Seed']).size().eq(120).all() and not d.isna().any().any()
assert d.groupby(['Profile','Method']+ids).Choice.nunique().eq(1).all()
assert d.groupby(['Profile','Method']+ids).MSE.nunique().eq(1).all()
d['fail']=d.Err1.gt(0).astype(int)+d.Err2.gt(0).astype(int)
d['BER']=(d.Err1+d.Err2)/512
a=d.groupby(k).agg(Failed=('fail','sum'),BLER=('fail',lambda x:x.mean()/2),BER=('BER','mean'),MSE=('MSE','mean'),Split=('Choice',lambda x:x.ne(0).mean()))
a['Words']=1200
a.to_csv('summary.csv')
print((100*a.BLER.unstack()).round(2))
print((100*a.Split.unstack().xs('OFDM',level=1)).round(2))
print('qhat/q',d[d.Profile=='Cut10Est'].qhat.mean()*32*10**.8)
i=np.random.default_rng(445).integers(120,size=(5000,5,120))+np.arange(5)[None,:,None]*120
rows=[]
for key,t in d.groupby(k[:2]):
    t=t.pivot(index=ids,columns='Method',values=['fail','Choice','MSE','Raw','Err1','Err2'])
    assert t.shape==(600,30)
    for field in ['MSE','Raw','Err1','Err2']:
        assert np.allclose(t[field].Guard,np.where(t.Choice.Guard==0,t[field].Pool,t[field].CV))
    for m,b in [('Fixed16','CV'),('Fixed16','Guard'),('CV','Guard'),('ML','Guard'),('Pool','Guard'),('ML','CV')]:
        v=50*(t.fail[m]-t.fail[b]).to_numpy()
        lo,hi=np.quantile(v[i].mean((1,2)),[.025,.975])
        rows.append([*key,m,b,v.mean(),lo,hi,np.count_nonzero(v)])
r=pd.DataFrame(rows,columns=k[:2]+['A','B','A_minus_B_pp','low','high','different_frames'])
r.to_csv('paired.csv',index=False)
print(r.query("B=='Guard' and A=='Fixed16'").round(2).to_string(index=False))
