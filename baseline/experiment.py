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
N,R,T,L,M=256,4,2,16,32
a=np.arange(N)
idx=np.stack([a,(13*a+1)%N,(37*a+2)%N])
def encode(u):
    z=np.zeros_like(u)
    for i in idx:z[...,i]^=u
    return np.concatenate([u,np.bitwise_xor.accumulate(z,axis=-1)],axis=-1)
p=np.random.default_rng(2412).permutation(512)
def run(seed,db,frames=250,extra=False):
    rng=np.random.default_rng([seed,db])
    def noise(*shape):return (rng.standard_normal(shape)+1j*rng.standard_normal(shape))/np.sqrt(2)
    n=10**(-db/10)
    u=rng.integers(2,size=(frames,T,N))
    c=encode(u)
    assert np.array_equal(decode(12*(1-2*c)),u)
    d=1-2*c[:,:,p]
    x=((d[:,:,::2]+1j*d[:,:,1::2])/np.sqrt(2)).transpose(0,2,1)
    h=noise(frames,L,R,T)/np.sqrt(R*L)
    H=np.fft.fft(h,N,axis=1)
    v=noise(frames,N,R)*np.sqrt(n)
    waves=[x,np.fft.fft(x,axis=1,norm='ortho')]
    ys=[(H@z[...,None])[...,0]+v for z in waves]
    data=[]
    def test(label,F,reg,scales):
        if extra and label!='posterior':return
        norm=None
        A=F.conj().swapaxes(-1,-2)
        W=np.linalg.solve(A@F+reg*np.eye(T),A)
        gain=np.diagonal(W@F,axis1=-2,axis2=-1).real
        for k,y in enumerate(ys):
            s=(W@y[...,None])[...,0]
            g=gain
            if k:
                s=np.fft.ifft(s,axis=1,norm='ortho')
                g=g.mean(1,keepdims=True)
            b=(2*np.sqrt(2)*s/(1-g)).transpose(0,2,1)
            ll=np.empty(c.shape)
            ll[:,:,p[::2]]=b.real
            ll[:,:,p[1::2]]=b.imag
            if label=='posterior':
                # Reuse the thermal-only filter. Additional conditional noise after W.
                norm=np.sum(abs(W)**2,axis=-1)
                if k:norm=norm.mean(1,keepdims=True)
                factor=1+T*beta*q*norm/(g*(1-g))
                adjusted=ll.copy()
                adjusted[:,:,p[::2]]/=factor.transpose(0,2,1)
                adjusted[:,:,p[1::2]]/=factor.transpose(0,2,1)
            for scale in (([0] if extra else scales+[0]) if label=="posterior" else scales):
                l=ll/scale if scale else adjusted
                errs=(decode(l)!=u).sum(-1)
                loss=np.logaddexp(0,-l*(1-2*c)).mean(-1)/np.log(2)
                data.append(pd.DataFrame(dict(seed=seed,db=db,frame=np.repeat(np.arange(frames),T),
                    user=np.tile(np.arange(T),frames),wave=['OFDM','SC-FDE'][k],method=label if scale else "fixed",
                    scale=scale or 1,raw=((l<0)!=c).sum(-1).ravel(),errors=errs.ravel(),loss=loss.ravel())))
    test('ideal',H,n,[1,1.5])
    # One separate training block. Orthogonal combs, unit energy per active pilot.
    P=np.empty_like(H)
    for t in range(T):
        off=4*t
        y=H[:,off::8,:,t]+np.sqrt(n)*noise(frames,M,R)
        taps=np.fft.ifft(y,axis=1)[:,:L]*np.exp(2j*np.pi*off*np.arange(L)/N)[None,:,None]
        P[:,:,:,t]=np.fft.fft(taps,N,axis=1)
    q=n*L/M
    assert abs(np.mean(abs(P-H)**2)/q-1)<.06
    beta=1/(1+R*q)
    est=beta*P
    assert abs(np.mean(abs(est-H)**2)/(beta*q)-1)<.06
    test('LS',P,n,[1])
    test('posterior',est,n,[.75,1,1.5,2])
    test('aware',est,n+T*beta*q,[1])
    return pd.concat(data)
if __name__=='__main__':
    import sys
    seed,db=map(int,sys.argv[1:3])
    path=f'frames_{seed}_{db}.csv'
    if sys.argv[3:]==['extra']:
        old=pd.read_csv(path)
        pd.concat([old[old.method!='fixed'],run(seed,db,extra=True)]).to_csv(path,index=False)
    else:run(seed,db).to_csv(path,index=False)
