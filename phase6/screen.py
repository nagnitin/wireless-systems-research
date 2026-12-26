# Independent channel-only follow-up. Permute whole tap vectors across delays.
from simulate import *
from time import perf_counter_ns
rng=np.random.default_rng(7800)
def screen(e):
    frac=np.array(cuts[1:])/24
    def score(x):
        y=x.cumsum(-1)
        return ((y[...,np.array(cuts[1:])-1]/y[...,-1:]-frac)/np.sqrt(frac*(1-frac))).max(-1)
    orig=score(e)
    ix=rng.random((len(e),199,24)).argsort(-1)
    null=score(e[np.arange(len(e))[:,None,None],ix])
    return (1+(null>=orig[:,None]).sum(1))<=10
if __name__=="__main__":
    out=[]
    for name,ratio,rho in [('Flat',1,0),('FlatCorr',1,.7),('Cut10',5.75,0),('Cut10Corr',5.75,.7),('Weak10',2,0)]:
        count=np.zeros(3,int)
        for _ in range(50):
            q=np.full(100,10**(-.8)/32)
            def noise(): return (rng.standard_normal((100,24,4,2))+1j*rng.standard_normal((100,24,4,2)))/np.sqrt(2)
            power=np.where(np.arange(24)<10,ratio,1.)
            Lc=np.linalg.cholesky(rho**abs(np.subtract.outer(np.arange(4),np.arange(4))))
            z=(Lc@noise())*np.sqrt(power/power.sum()/4)[None,:,None,None]+noise()*np.sqrt(q[0])
            cv=select(z,q)[1]
            chosen=cv[3]>0
            count+=[chosen.sum(),(cv[4]>0).sum(),(chosen & screen((abs(z)**2).mean((2,3)))).sum()]
        out.append([name,5000,*count])
    df=pd.DataFrame(out,columns=['Profile','Frames','CV','Guard','PermutationCV'])
    print(df);df.to_csv('screen.csv',index=False)
    def fixed():
        e=(abs(z)**2).mean((2,3))
        return np.hstack([np.repeat((1-q/np.maximum(q,a.mean(1)))[:,None],a.shape[1],axis=1) for a in [e[:,:16],e[:,16:]]])
    def guarded(perm):
        pool,_,b,_=fit(z,q)
        e=(abs(z)**2).mean((2,3))
        keep=screen(e) if perm else np.any(np.stack([e[:,:k].mean(1)/e[:,k:].mean(1) for k in cuts[1:]],1)>crit,1)
        return np.where(keep[:,None],b,pool)
    assert np.allclose(guarded(False),select(z,q)[0][4])
    ops=[fixed,lambda:fit(z,q)[2],lambda:guarded(False),lambda:guarded(True)]
    times=np.zeros((31,4))
    for r in range(31):
        for j in rng.permutation(4):
            t=perf_counter_ns();ops[j]();times[r,j]=(perf_counter_ns()-t)/100000
    df=pd.DataFrame(times,columns=['Fixed16','CV','Guard','PermutationCV']);print(df.median());df.to_csv('time_us.csv',index=False)
