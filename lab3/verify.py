from pathlib import Path
import pandas as pd
import numpy as np
import os
os.chdir(Path(__file__).resolve().parent)
p='Split12 Split16 Split20 Exponential Uniform'.split()
w=['OFDM','SC-FDE']
m='Switch Pooled GroupBasic GroupLLR GroupFull KnownPDP'.split()
s=pd.read_csv('summary.csv')
d=pd.concat([pd.read_csv(f'frames{i}.csv') for i in [6,8,10]])
k=['dB','Profile','Wave','Method']
assert len(d)==64800 and len(s)==180 and not s.duplicated(k).any()
assert np.isfinite(d.to_numpy()).all()
assert not d.duplicated(k+['Seed','Frame']).any()
assert d.Seed.isin([301,302,303]).all() and d.Frame.between(1,120).all()
assert d.Raw.between(0,1024).all() and d[['Err1','Err2']].isin(range(257)).all().all()
for col,labels in zip(k[1:],[p,w,m]):
    d[col]=d[col].map(dict(enumerate(labels,1)))
d['fail']=(d.Err1>0).astype(int)+(d.Err2>0)
d['err']=d.Err1+d.Err2
a=d.groupby(k).agg(MSE=('MSE','mean'),Failed=('fail','sum'),Words=('fail','size'),BER=('err','mean'),RawBER=('Raw','mean'))
a['Words']*=2
assert (a.Words==720).all()
a['BLER']=a.Failed/a.Words
a['BER']/=512
a['RawBER']/=1024
b=s.set_index(k).sort_index()
assert a.index.equals(b.index)
np.testing.assert_allclose(a[b.columns],b,atol=1e-12)
a.to_csv('verified.csv')
rng=np.random.default_rng(97242)
ix=rng.integers(120,size=(5000,3,120))+np.arange(3)[None,:,None]*120
out=[]
for key,x in d.groupby(k[:3]):
    t=x.pivot(index=['Seed','Frame'],columns='Method',values=['Raw','MSE','fail']).sort_index()
    assert t.shape==(360,18) and not t.isna().any().any()
    assert t.Raw.GroupBasic.equals(t.Raw.GroupLLR)
    assert t.MSE.GroupBasic.equals(t.MSE.GroupLLR) and t.MSE.GroupBasic.equals(t.MSE.GroupFull)
    for i,j in [(1,3),(3,4),(4,5),(3,5),(2,5),(5,6),(1,5)]:
        v=50*(t.fail[m[i-1]]-t.fail[m[j-1]]).to_numpy()
        lo,hi=np.quantile(v[ix].mean((1,2)),[.025,.975])
        out.append([*key,m[i-1],m[j-1],v.mean(),lo,hi,np.count_nonzero(v)])
r=pd.DataFrame(out,columns=k[:3]+['A','B','A_minus_B_pp','lower','upper','different_frames'])
r.to_csv('paired.csv',index=False)
print('Verified all 180 rows. BLER in percent')
print((100*a.BLER.unstack().reindex(columns=m)).round(2).to_string())
print(r[(r.dB==8)&(r.Profile=='Split16')].round(2).to_string(index=False))

