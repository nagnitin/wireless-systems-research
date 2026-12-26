from pathlib import Path
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
import os
os.chdir(Path(__file__).resolve().parent)
d=pd.concat([pd.read_csv(f'run_{i}_{j}.csv') for i in range(401,404) for j in [7,8,9]])
k=['dB','Profile','Wave','Method']; f=['Seed','Frame']
assert len(d)==60480 and not d.duplicated(k+f).any() and not d.isna().any().any()
assert d.groupby(k+['Seed']).size().eq(120).all()
assert d.groupby(['dB','Profile']+f).Choice.nunique().eq(1).all()
assert d.groupby(['dB','Profile','Method']+f).MSE.nunique().eq(1).all()
assert d[['Err1','Err2']].isin(range(257)).all().all() and d.Raw.between(0,1024).all()
d['Fail']=(d.Err1>0).astype(int)+(d.Err2>0)
d['BER']=(d.Err1+d.Err2)/512
a=d.groupby(k).agg(Failed=('Fail','sum'),BLER=('Fail',lambda x:x.mean()/2),BER=('BER','mean'),MSE=('MSE','mean'))
a['Words']=720
assert len(a)==168
a.to_csv('summary.csv')
u=d.drop_duplicates(['dB','Profile']+f)
pd.crosstab([u.dB,u.Profile],u.Choice).to_csv('cuts.csv')
print('Batched median fit microseconds/frame',u.Fit_us.median())
ix=np.random.default_rng(421).integers(120,size=(5000,3,120))+np.arange(3)[None,:,None]*120
rows=[]
for key,x in d.groupby(k[:3]):
    t=x.pivot(index=f,columns='Method',values='Fail').sort_index()
    assert t.shape==(360,4) and t.notna().all().all()
    for m in ['Pooled','Fixed16','KnownPDP']:
        v=50*(t[m]-t.Adaptive).to_numpy()
        lo,hi=np.quantile(v[ix].mean((1,2)),[.025,.975])
        rows.append([*key,m,v.mean(),lo,hi])
r=pd.DataFrame(rows,columns=k[:3]+['Baseline','Gain_pp','Low','High'])
r.to_csv('paired.csv',index=False)
print((100*a.BLER.loc[8].unstack()).round(2))
print(r.query("Baseline=='Fixed16' and dB==8").round(2))
fig,ax=plt.subplots(1,3,figsize=(12,4.5),sharey=True)
order=['Ratio12','Ratio16','Ratio20','Tail12','Tail20','Exponential','Uniform']
for axis,db in zip(ax,[7,8,9]):
    axis.axvline(0,color='grey',lw=1)
    for wave,shift,col in [('OFDM',-.13,'#006d77'),('SC-FDE',.13,'#c1502a')]:
        b=r.query("Baseline=='Fixed16' and dB==@db and Wave==@wave").set_index('Profile').loc[order]
        axis.errorbar(b.Gain_pp,np.arange(7)+shift,xerr=[b.Gain_pp-b.Low,b.High-b.Gain_pp],fmt='o',color=col,label=wave,capsize=3,ms=5)
    axis.set_title(str(db)+' dB');axis.set_yticks(range(7),order);axis.grid(axis='y',alpha=.15)
    axis.spines[['top','right']].set_visible(False)
ax[0].invert_yaxis()
fig.legend(*ax[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
fig.suptitle('Block error reduction vs. fixed split at tap 16',fontsize=16)
fig.text(.5,.112,'Percentage points with paired 95% intervals    •    Positive values favor adaptive selection',ha='center')
fig.tight_layout(rect=(0,.16,1,.98));fig.savefig('gains.png',dpi=170)
