import ctypes as ct, numpy as np, pandas as pd
from pathlib import Path
lib=ct.CDLL(str(Path(__file__).resolve().with_name('spa.so')))
lib.decode.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p]
lib.decode.restype=None
def decode(x):
    x=np.ascontiguousarray(x,dtype=np.float64)
    out=np.empty((*x.shape[:-1],256),np.int32)
    lib.decode(x.size//512,x.ctypes.data,out.ctypes.data)
    return out
N,R,T,L,M=256,4,2,24,32
a=np.arange(N)
idx=np.stack([a,(13*a+1)%N,(37*a+2)%N])
def encode(u):
    z=np.zeros_like(u)
    for i in idx:z[...,i]^=u
    return np.concatenate([u,np.bitwise_xor.accumulate(z,axis=-1)],axis=-1)
p=np.random.default_rng(2412).permutation(512)
from time import perf_counter
from scipy.io import savemat
cuts=[0,8,12,16,20]
def fit(z,q):
    # Hold out one link at a time. Predict its complex Gaussian variance.
    e=abs(z.reshape(len(z),24,8))**2
    scores=[]; weights=[]
    for cut in cuts:
        score=np.zeros(len(z)); b=[]
        for block in (np.split(e,[cut],axis=1) if cut else [e]):
            a=block.mean(1)
            v=np.maximum(q,(a.sum(1,keepdims=True)-a)/7)
            score+=block.shape[1]*(np.log(v)+a/v).sum(1)
            b.append(np.repeat(1-q/np.maximum(q,a.mean(1,keepdims=True)),block.shape[1],1))
        scores.append(score); weights.append(np.hstack(b))
    j=np.argmin(scores,axis=0)
    return weights[0],weights[3],np.stack(weights,1)[np.arange(len(z)),j],np.array(cuts)[j]
def run(seed,db,frames=120):
    rng=np.random.default_rng([seed,db])
    def noise(*shape):return (rng.standard_normal(shape)+1j*rng.standard_normal(shape))/np.sqrt(2)
    n=10**(-db/10); q=n/M
    u=rng.integers(2,size=(frames,T,N))
    c=encode(u)
    assert np.array_equal(decode(12*(1-2*c)),u)
    d=1-2*c[:,:,p]
    x=((d[:,:,::2]+1j*d[:,:,1::2])/np.sqrt(2)).transpose(0,2,1)
    base=noise(frames,L,R,T)
    v=noise(frames,N,R)*np.sqrt(n)
    pilot=noise(frames,M,R,T)*np.sqrt(n)
    savemat(f'input_{seed}_{db}.mat',dict(U=u.astype(bool),perm=p+1,base=base,V=v,pilot=pilot))
    l=np.arange(L)
    profiles={f'Ratio{k}':np.where(l<k,5.75,1) for k in [12,16,20]}
    for k in [12,20]:profiles[f'Tail{k}']=np.where(l<k,.92/k,.08/(L-k))
    profiles.update(Exponential=np.exp(-l/5),Uniform=np.ones(L))
    data=[]
    for name,power in profiles.items():
        power=power/power.sum()/R
        h=base*np.sqrt(power)[None,:,None,None]
        H=np.fft.fft(h,N,axis=1)
        z=np.empty_like(h)
        for t in range(T):
            obs=H[:,4*t::8,:,t]
            phase=np.exp(2j*np.pi*4*t*l/N)[None,:,None]
            assert np.max(abs(np.fft.ifft(obs,axis=1)[:,:L]*phase-h[:,:,:,t]))<1e-10
            z[:,:,:,t]=np.fft.ifft(obs+pilot[:,:,:,t],axis=1)[:,:L]*phase
        tic=perf_counter()
        pool,fixed,adaptive,choice=fit(z,q)
        us=(perf_counter()-tic)*1e6/frames
        ys=[(H@a[...,None])[...,0]+v for a in [x,np.fft.fft(x,axis=1,norm='ortho')]]
        for method,b in zip(['Pooled','Fixed16','Adaptive','KnownPDP'],[pool,fixed,adaptive,np.broadcast_to(power/(power+q),pool.shape)]):
            F=np.fft.fft(z*b[:,:,None,None],N,axis=1)
            mse=np.mean(abs(F-H)**2,axis=(1,2,3))
            reg=(n+T*q*b.sum(1))[:,None,None,None]
            A=F.conj().swapaxes(-1,-2)
            W=np.linalg.solve(A@F+reg*np.eye(T),A)
            gain=np.diagonal(W@F,axis1=-2,axis2=-1).real
            for k,y in enumerate(ys):
                s=(W@y[...,None])[...,0]; g=gain
                if k:
                    s=np.fft.ifft(s,axis=1,norm='ortho')
                    g=g.mean(1,keepdims=True)
                soft=(2*np.sqrt(2)*s/(1-g)).transpose(0,2,1)
                ll=np.empty(c.shape)
                ll[:,:,p[::2]]=soft.real
                ll[:,:,p[1::2]]=soft.imag
                assert np.isfinite(ll).all()
                errs=(decode(ll)!=u).sum(-1)
                data.append(pd.DataFrame(dict(Seed=seed,Frame=np.arange(1,frames+1),dB=db,Profile=name,Wave=['OFDM','SC-FDE'][k],Method=method,Choice=choice,MSE=mse,Raw=((ll<0)!=c).sum((1,2)),Err1=errs[:,0],Err2=errs[:,1],Fit_us=us)))
    pd.concat(data).to_csv(f'run_{seed}_{db}.csv',index=False)
if __name__=='__main__':
    import sys
    run(*map(int,sys.argv[1:]))
