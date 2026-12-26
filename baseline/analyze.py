import pandas as pd,numpy as np
from pathlib import Path
files=[f'frames_{s}_{d}.csv' for s in range(101,105) for d in [4,6,8]]
df=pd.concat([pd.read_csv(f) for f in files])
assert len(df)==12*500*18
df['failed']=df.errors>0
df['ber']=df.errors/256
df['rawber']=df.raw/512
df['model']=df.method.where(df.method!='posterior','P'+df.scale.astype(str))
df.loc[(df.method=='ideal')&(df.scale>1),'model']='ideal1.5'
df.to_csv('paired.csv.gz',index=False,compression='gzip')
g=df.groupby(['db','wave','model','seed']).agg(bler=('failed','mean'),ber=('ber','mean'),rawber=('rawber','mean'),loss=('loss','mean'),failed_words=('failed','sum')).reset_index()
g.to_csv('by_seed.csv',index=False)
rng=np.random.default_rng(222)
out=[]
for (db,w),sub in df.groupby(['db','wave']):
    val=sub[sub.seed==101].groupby('model').loss.mean()
    pick=val[val.index.str.startswith('P')].idxmin()
    test=sub[sub.seed!=101]
    m=test.groupby(['seed','frame','model']).failed.mean().unstack()
    assert m.shape==(750,9)
    ix=rng.integers(250,size=(4000,3,250))+np.arange(3)[None,:,None]*250
    for name,d in test.groupby('model'):
        diff=(m.aware-m[name]).values
        lo,hi=np.quantile(diff[ix].mean((1,2)),[.025,.975])
        out.append([db,w,pick,name,d.failed.sum(),d.failed.mean(),d.ber.mean(),d.rawber.mean(),d.loss.mean(),diff.mean(),lo,hi])
res=pd.DataFrame(out,columns='db wave selected model failed_words bler ber rawber loss aware_minus_model lo hi'.split())
res.to_csv('heldout.csv',index=False)
print(res.query('model==selected or model in ["LS","ideal","aware","P1.0"]').round(5).to_string(index=False))
