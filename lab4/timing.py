import numpy as np,pandas as pd
from time import perf_counter_ns
from simulate import fit
rng=np.random.default_rng(991)
z=(rng.normal(size=(120,24,4,2))+1j*rng.normal(size=(120,24,4,2)))/10
q=10**(-.8)/32
def baseline(z,q,cut):
    e=(abs(z)**2).mean((2,3))
    blocks=[e[:,:cut],e[:,cut:]] if cut else [e]
    return np.hstack([np.repeat(1-q/np.maximum(q,a.mean(1,keepdims=True)),a.shape[1],axis=1) for a in blocks])
ops=[lambda:baseline(z,q,0),lambda:baseline(z,q,16),lambda:fit(z,q)]
for i in range(2):np.testing.assert_allclose(ops[i](),ops[2]()[i])
times=np.zeros((51,3))
for j in range(51):
    for i in rng.permutation(3):
        start=perf_counter_ns()
        for _ in range(10):ops[i]()
        times[j,i]=(perf_counter_ns()-start)/1e3/120/10
df=pd.DataFrame(times,columns=['Pooled','Fixed16','Adaptive'])
df.to_csv('timing_us.csv',index=False)
print(df.median())
