from experiment import *
rng=np.random.default_rng(802)
rows=[]
for r in [4,8,16,32,64]:
 q=10**(-.8)/32
 e=rng.exponential(size=(40,24,2*r))*((profile('Step')**2).sum(0)[:,None]/r+q)
 for j in range(24):
    for method in rng.permutation(['ML','CV','Guard','Perm']):
        gen=np.random.default_rng(88+j)
        start=perf_counter()
        weights(e,q,method,gen)
        if j>=3:rows.append((r,method,j,(perf_counter()-start)*1e6/40))
a=pd.DataFrame(rows,columns=['R','Method','Trial','us'])
a.to_csv('timings.csv',index=False)
s=a.groupby(['R','Method']).us.median().unstack()
s.to_csv('median_us.csv');print(s.round(2))
