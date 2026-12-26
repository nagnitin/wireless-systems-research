from pathlib import Path
import pandas as pd, numpy as np
import os
os.chdir(Path(__file__).resolve().parent)
ref=Path('..')
keys=['dB','Profile','Wave','Method']
frame=keys+['Seed','Frame']
m=pd.concat([pd.read_csv(f'frames{i}.csv') for i in (7,8,9)])
p=pd.concat([pd.read_csv(x) for x in sorted(ref.glob('run_*.csv'))])
for key,names in zip(keys[1:],['Ratio12 Ratio16 Ratio20 Tail12 Tail20 Exponential Uniform','OFDM SC-FDE','Pooled Fixed16 Adaptive KnownPDP']):
    m[key]=m[key].map(dict(enumerate(names.split(),1)))
assert len(m)==len(p)==60480
def match(a,b,k):
    a=a.set_index(k,verify_integrity=True).sort_index()
    b=b.set_index(k,verify_integrity=True).sort_index()
    assert a.index.equals(b.index) and not a.isna().any().any() and not b.isna().any().any()
    return a,b
a,b=match(m,p,frame)
s,t=match(pd.read_csv('summary.csv'),pd.read_csv(ref/'summary.csv'),keys)
assert len(s)==168
def aggregate(x):
    y=x.assign(Failed=x.Err1.gt(0).astype(int)+x.Err2.gt(0).astype(int),Bits=x.Err1+x.Err2).groupby(keys)
    z=y[['Failed','Bits']].sum()
    z['Words']=2*y.size()
    z['BER']=z.Bits/(z.Words*256)
    z['BLER']=z.Failed/z.Words
    z['MSE']=y.MSE.mean()
    return z
for x,y in [(m,s),(p,t)]:
    z=aggregate(x)
    np.testing.assert_allclose(z[y.columns],y,rtol=0,atol=1e-12)
lines=[]
for label,x,y,cols in [('frame',a,b,['Choice','MSE','Raw','Err1','Err2']),('summary',s,t,['Failed','Words','BLER','BER','MSE'])]:
    for col in cols:
        tol=1e-12 if col in ('MSE','BER','BLER') else 0
        diff=abs(x[col]-y[col])
        lines.append([label,col,len(diff),int((diff>tol).sum()),diff.max(),tol])
v=pd.DataFrame(lines,columns=['Level','Field','Compared','Differences','MaxAbsDifference','Tolerance'])
v.to_csv('audit.csv',index=False)
print(v.to_string(index=False))
delta=(a[['Raw','Err1','Err2','Choice']]-b[['Raw','Err1','Err2','Choice']])
delta[delta.ne(0).any(axis=1)].to_csv('frame_differences.csv')
comparison=s.join(t,lsuffix='_matlab',rsuffix='_python')
comparison.to_csv('comparison.csv')
print(comparison.loc[(8,'Ratio12')][['Failed_matlab','Failed_python']])
print('Different failure status per user:',((a[['Err1','Err2']]>0)!=(b[['Err1','Err2']]>0)).sum().to_dict())

