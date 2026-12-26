import pandas as pd, numpy as np
t=pd.read_csv('trials.csv')
s=pd.read_csv('summary.csv')
assert len(t)==45000 and len(s)==30
for r in s.itertuples():
 d=t[(t.Wave==r.Wave)&(t.Receiver==r.Receiver)&(t.dB==r.dB)]
 assert len(d)==r.Words==1500 and (d.InfoErrors>0).sum()==r.Failed
 assert np.allclose([r.BER,r.BLER],[d.InfoErrors.mean()/256,r.Failed/1500])
rng=np.random.default_rng(2612)
out=[]
for (wave,db),g in t.groupby(['Wave','dB']):
 x=g.pivot(index=['Seed','Frame','User'],columns='Receiver',values='InfoErrors')
 assert x.shape==(1500,5) and not x.isna().any().any()
 y=(x>0).groupby(level=[0,1]).mean()
 idx=rng.integers(250,size=(5000,3,250))+np.arange(3)[None,:,None]*250
 for name in ['Pilot LS','Shrinkage','LLR correction']:
  diff=(y[name]-y['Aware MMSE']).to_numpy()*100
  lo,hi=np.quantile(diff[idx].mean((1,2)),[.025,.975])
  out.append([wave,db,name,diff.mean(),lo,hi])
p=pd.DataFrame(out,columns=['Wave','dB','Reference','Reduction_pp','Low95','High95'])
p.to_csv('paired.csv',index=False)
print(p[p.dB==8])
