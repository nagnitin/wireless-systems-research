import numpy as np, pandas as pd
df=pd.read_csv('frames.csv')
s=pd.read_csv('summary.csv')
assert len(df)==22500 and len(s)==30
assert not df.duplicated(['Seed','Frame','Wave','Profile','Method']).any()
rng=np.random.default_rng(2612)
ix=rng.integers(250,size=(5000,3,250))+np.arange(3)[None,:,None]*250
out=[]
for (k,a),g in df.groupby(['Wave','Profile']):
    fall=[]
    for j,d in g.groupby('Method'):
        d=d.sort_values(['Seed','Frame'])
        e=d[['Err1','Err2']].values
        assert e.shape==(750,2)
        h=s.iloc[(k-1)*15+(a-1)*5+j-1]
        assert (e>0).sum()==h.Failed and h.Words==1500
        assert np.allclose([e.mean()/256,(e>0).mean(),d.MSE.mean(),d.Use24.mean()],[h.BER,h.BLER,h.MSE,h.SwitchRate])
        if j==1: short=e
        if j==2: long=e
        if j==3: assert np.array_equal(e,np.where(d.Use24.values[:,None],long,short))
        fall.append((e>0).mean(1))
    for i,j in [(0,1),(2,3),(4,3)]:
        diff=100*(fall[i]-fall[j])
        lo,hi=np.quantile(diff[ix].mean((1,2)),[.025,.975])
        out.append([h.Wave,h.Profile,s.Method.iloc[i],s.Method.iloc[j],diff.mean(),lo,hi])
p=pd.DataFrame(out,columns=['Wave','Profile','A','B','A_minus_B_pp','Lower95','Upper95'])
p.to_csv('paired.csv',index=False)
print(p.round(2))
