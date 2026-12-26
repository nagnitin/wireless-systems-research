from experiment import *
# Independent parity and graph checks
A=np.zeros((N,2*N),int)
for i in idx:A[i,a]=1
A[a,a+N]=1
A[a[1:],a[:-1]+N]=1
s=np.triu(A.T@A,1)
assert (s*(s-1)//2).sum()==16
c=encode(np.eye(N,dtype=int))
assert ((A@c.T)%2==0).all()
assert np.array_equal(decode(12*(1-2*c)),c[:,:N])
# All 16 QPSK pair comparisons
z=np.array([1+1j,1-1j,-1+1j,-1-1j])
bits=(z.real[:,None]!=z.real).astype(int)+(z.imag[:,None]!=z.imag)
assert np.array_equal(np.bincount(bits.ravel()),[4,8,4])
# Verify noiseless pilot phase, arbitrary fixed filter variance, SC-FDE averaging
rng=np.random.default_rng(44)
h=rng.normal(size=(L,R,T))+1j*rng.normal(size=(L,R,T))
F=np.fft.fft(h/np.sqrt(2*R*L),N,axis=0)
for t in range(T):
    off=t*4
    taps=np.fft.ifft(F[off::8,:,t],axis=0)[:L]*np.exp(2j*np.pi*off*np.arange(L)/N)[:,None]
    assert np.allclose(np.fft.fft(taps,N,axis=0),F[:,:,t])
for n in [.1,1,10]:
    D=F.conj().swapaxes(1,2)
    W=np.linalg.solve(D@F+n*np.eye(T),D)
    B=W@F
    g=np.diagonal(B,axis1=1,axis2=2).real
    w=(abs(W)**2).sum(-1)
    pow_out=(abs(B)**2).sum(-1)+(n+.13)*w
    assert np.allclose(pow_out-g*g,g*(1-g)+.13*w)
    gm=g.mean(0)
    assert np.allclose(pow_out.mean(0)-gm*gm,gm*(1-gm)+.13*w.mean(0))
df=pd.read_csv('paired.csv.gz')
assert len(df)==108000 and df.loss.ge(0).all()
keys=['db','seed','frame','user','wave']
r=df.pivot(index=keys,columns='model',values='raw')
assert not r.isna().any().any()
assert (r.ideal==r['ideal1.5']).all()
for name in ['P0.75','P1.5','P2.0','fixed']:assert (r[name]==r['P1.0']).all()
for row in pd.read_csv('heldout.csv').itertuples():
    sub=df[(df.db==row.db)&(df.wave==row.wave)&(df.model==row.model)&(df.seed!=101)]
    assert len(sub)==1500 and (sub.errors>0).sum()==row.failed_words
# One end-to-end replay of the combined implementation
actual=run(104,8)
x=df[(df.seed==104)&(df.db==8)][actual.columns]
order=keys+['method','scale']
pd.testing.assert_frame_equal(x.sort_values(order).reset_index(drop=True),actual.sort_values(order).reset_index(drop=True),check_exact=False,atol=1e-12,rtol=1e-12)
print('Passed parity, graph, clean SPA, QPSK counts, pilots, variance, paired results and seed 104 replay at 8 dB.')
