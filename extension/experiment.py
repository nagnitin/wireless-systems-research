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
from scipy.stats import f
from functools import lru_cache
import os
os.chdir(Path(__file__).resolve().parent)
cuts=np.array([0,8,12,16,20])
@lru_cache(None)
def profile(name):
    if name in ['A','C']:
        tab=pd.read_csv('profiles.csv')
        t=tab[tab.model==name]
        delay=t.delay.to_numpy()*7.68e6*200e-9
        power=10**(t.power_dB.to_numpy()/10)
        kernel=np.zeros((24,24))
        for j,d in enumerate(delay):
            start=int(d)
            g=np.sinc(np.arange(9)-4-(d-start))*np.kaiser(9,5)
            assert start+8<24<=32
            kernel[j,start:start+9]=g/np.linalg.norm(g)*np.sqrt(power[j]/power.sum())
        return kernel
    power=np.where(np.arange(24)<10,5.75 if name=='Step' else 1.,1.)
    return np.diag(np.sqrt(power/power.sum()))
@lru_cache(None)
def critical(r):
    return f.isf(.05/4,4*r*cuts[1:],4*r*(24-cuts[1:]))
def weights(e,q,mode,gen):
    m,h,k=e.shape
    mean=e.mean(2);scores=[];B=[];ratios=[]
    for c in cuts:
        cost=np.zeros(m);b=[]
        for sl in ([slice(None)] if c==0 else [slice(c),slice(c,None)]):
            block=e[:,sl]; a=block.mean(1); pooled=a.mean(1)
            u=np.maximum(q,pooled)
            if mode=='ML': score=np.log(u)+pooled/u
            else:
                v=np.maximum(q,(a.sum(1,keepdims=True)-a)/(k-1))
                score=(np.log(v)+a/v).mean(1)
            cost+=score*block.shape[1]
            b.append(np.repeat((1-q/u)[:,None],block.shape[1],axis=1))
        if c>0: ratios.append(mean[:,:c].mean(1)/mean[:,c:].mean(1))
        scores.append(cost);B.append(np.hstack(b))
    j=np.argmin(scores,axis=0)
    if mode=='Guard':j*=np.any(np.stack(ratios,1)>critical(k//2),axis=1)
    if mode=='Perm':
        frac=cuts[1:]/24
        def stat(x):
            s=x.cumsum(-1)
            return ((s[...,cuts[1:]-1]/s[...,-1:]-frac)/np.sqrt(frac*(1-frac))).max(-1)
        ix=gen.random((m,199,24)).argsort(-1)
        j*=(1+(stat(mean[np.arange(m)[:,None,None],ix])>=stat(mean)[:,None]).sum(1)<=10)
    if mode=='Fixed':j[:]=3
    return np.stack(B,1)[np.arange(m),j],cuts[j]
def run(seed,job):
    m=40; out=[]; confirm=job=='confirm'
    for r in ([4,8,16,32,64] if job=='array' else [4]):
        rng=np.random.default_rng([seed,r])
        def cn(*shape):return (rng.standard_normal(shape)+1j*rng.standard_normal(shape))/np.sqrt(2)
        u=rng.integers(2,size=(m,2,N));code=encode(u)
        d=1-2*code[:,:,p];x=((d[:,:,0::2]+1j*d[:,:,1::2])/np.sqrt(2)).transpose(0,2,1)
        base=cn(m,24,r,T);noise=cn(m,N,r);pilot=cn(m,M,r,T)
        for name in (['Step'] if job=='array' else ['A','C'] if confirm else ['Flat','Step','A','C']):
          h0=(profile(name).T@base.reshape(m,24,-1)).reshape(base.shape)
          for norm in (['total','branch'] if job=='array' and r>4 else ['total']):
            h=h0/np.sqrt(r if norm=='total' else 4)
            H=np.fft.fft(h,N,axis=1)
            for db in ([4,8,12] if job=='array' else [8] if confirm else [6,8,10]):
                n=10**(-db/10);q=n/M
                z=np.empty_like(h)
                for t in range(T):
                    obs=H[:,4*t::8,:,t]
                    phase=np.exp(2j*np.pi*4*t*np.arange(24)/N)[None,:,None]
                    assert np.max(abs(np.fft.ifft(obs,axis=1)[:,:24]*phase-h[:,:,:,t]))<1e-10
                    z[:,:,:,t]=np.fft.ifft(obs+np.sqrt(n)*pilot[:,:,:,t],axis=1)[:,:24]*phase
                y=[(H@a[...,None])[...,0]+np.sqrt(n)*noise for a in [x,np.fft.fft(x,axis=1,norm='ortho')]]
                for method in (['ML','CV'] if job=='array' else ['CV'] if confirm else ['ML','CV','Guard','Perm']):
                    start=perf_counter()
                    b,choice=weights(abs(z.reshape(m,24,2*r))**2,q,method,np.random.default_rng([seed,db,99]))
                    fit=(perf_counter()-start)*1e6/m
                    tic=perf_counter()
                    F=np.fft.fft(z*b[:,:,None,None],N,axis=1)
                    mse=np.mean(abs(F-H)**2,axis=(1,2,3))
                    reg=n+2*q*b.sum(1)
                    A=F.conj().swapaxes(-1,-2)
                    G=A@F
                    inv=np.linalg.inv(G+reg[:,None,None,None]*np.eye(2))
                    gain=np.diagonal(inv@G,axis1=-2,axis2=-1).real
                    common=perf_counter()-tic
                    for k,wave in enumerate(['OFDM','SC-FDE']):
                        tic=perf_counter()
                        rhs=A@y[k][...,None]
                        lin=(inv@rhs)[...,0]
                        var=np.ones((m,T)); pred=np.zeros_like(lin)
                        for it in range(1,5 if k and method=='CV' and job!='array' else 2):
                            if not k: soft=2*np.sqrt(2)*lin/(1-gain)
                            else:
                                # W = (H^H H D + lambda I)^-1 H^H, D = diag(1-rho^2).
                                w=inv if it==1 else np.linalg.inv(G*var[:,None,None,:]+reg[:,None,None,None]*np.eye(2))
                                D=w@G
                                g=np.diagonal(D,axis1=-2,axis2=-1).real.mean(1)
                                W=w/g[:,None,:,None]
                                B=D/g[:,None,:,None]-np.eye(2)
                                est=np.fft.ifft((W@rhs-B@pred[...,None])[...,0],axis=1,norm='ortho')
                                # Average residual power under the soft-feedback error model.
                                v=((abs(B)**2*var[:,None,None,:]).sum(-1)+reg[:,None,None]*np.diagonal(W@G@W.conj().swapaxes(-1,-2),axis1=-2,axis2=-1).real).mean(1)
                                soft=2*np.sqrt(2)*est/v[:,None,:]
                                if it==1:
                                    ref=2*np.sqrt(2)*np.fft.ifft(lin,axis=1,norm='ortho')/(1-gain.mean(1,keepdims=True))
                                    assert np.allclose(soft,ref,atol=1e-9)
                                sr=np.tanh(soft.real/2);si=np.tanh(soft.imag/2)
                                pred=np.fft.fft((sr+1j*si)/np.sqrt(2),axis=1,norm='ortho')
                                var=1-((abs(sr)+abs(si)).mean(1)/2)**2
                            ll=np.empty(code.shape)
                            ll[:,:,p[::2]]=soft.real.transpose(0,2,1);ll[:,:,p[1::2]]=soft.imag.transpose(0,2,1)
                            assert np.isfinite(ll).all()
                            err=(decode(ll)!=u).sum(2)
                            us=fit+1e6*(common+perf_counter()-tic)/m
                            out.append(pd.DataFrame(dict(Job=job,R=r,Power=norm,Channel=name,dB=db,Method=method,Wave=wave,Iteration=it,Seed=seed,Frame=np.arange(m),Cut=choice,MSE=mse,Raw=((ll<0)!=code).sum((1,2)),E1=err[:,0],E2=err[:,1],Fit_us=fit,Receiver_us=us)))
    pd.concat(out).to_csv(f'{job}_{seed}.csv.gz',index=False)
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]),sys.argv[2])
