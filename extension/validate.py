import numpy as np,pandas as pd
d=pd.concat([pd.read_csv(f'confirm_{s}.csv.gz') for s in range(701,731)])
assert len(d)==12000 and d.dB.eq(8).all() and d.Method.eq('CV').all()
d['Failed']=(d[['E1','E2']]>0).sum(axis=1)
d['BER']=(d.E1+d.E2)/512
s=d.groupby(['Channel','Wave','Iteration']).agg(Failed=('Failed','sum'),BER=('BER','mean'),Words=('Frame','size'),Time_us=('Receiver_us','median'))
s.Words*=2
assert (s.Words==2400).all()
s['BLER']=s.Failed/s.Words
print(s.round(5));s.to_csv('holdout.csv')
rng=np.random.default_rng(411);rows=[]
for ch,z in d.query("Wave=='SC-FDE'").groupby('Channel'):
 a=z.pivot(index=['Seed','Frame'],columns='Iteration',values='Failed').to_numpy()
 assert a.shape==(1200,4) and np.isfinite(a).all()
 for i,j in [(0,3),(0,1),(1,3)]:
    diff=50*(a[:,i]-a[:,j])
    boot=np.concatenate([diff.reshape(30,40)[np.arange(30)[None,:,None],rng.integers(40,size=(250,30,40))].mean((1,2)) for _ in range(40)])
    rows.append([ch,i+1,j+1,diff.mean(),*np.percentile(boot,[2.5,97.5]),sum(diff>0),sum(diff<0)])
t=pd.DataFrame(rows,columns=['Channel','From','To','Reduction_pp','Low','High','BetterFrames','WorseFrames'])
print(t.round(3));t.to_csv('holdout_pairs.csv',index=False)
