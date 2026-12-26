# Reuse the saved frame decisions for the two branches of permutation gating.
from simulate import *
from scipy.io import loadmat
from screen import screen
def extra():
    out=[]
    for seed in range(501,506):
        ref=pd.read_csv(f'run_{seed}_8.csv')
        data=loadmat(f'input_{seed}_8.mat')
        n=10**(-.8); L=24; u=data['U'].astype(int); c=encode(u)
        d=1-2*c[:,:,p]
        x=((d[:,:,::2]+1j*d[:,:,1::2])/np.sqrt(2)).transpose(0,2,1)
        base=data['base'];pilot=data['pilot'];v=data['V']
        l=np.arange(L)
        corr=np.linalg.cholesky(.7**abs(np.subtract.outer(np.arange(R),np.arange(R))))
        for name in ref.Profile.unique():
            cut=18 if name=='Cut18' else 10
            ratio=1 if name.startswith('Flat') else (2 if name=='Weak10' else 5.75)
            power=np.where(l<cut,ratio,1.)
            h=base*np.sqrt(power/power.sum()/R)[None,:,None,None]
            if name.endswith('Corr'):h=corr@h
            H=np.fft.fft(h,N,axis=1)
            taps=h+np.fft.ifft(pilot,axis=1)[:,:L]*np.exp(2j*np.pi*l[:,None,None]*np.array([0,4])/N)
            gate=screen((abs(taps)**2).mean((2,3)))
            block=ref[ref.Profile==name]
            q=block.query("Method=='CV' and Wave=='OFDM'").sort_values('Frame').qhat.to_numpy()
            _,_,b,ix=fit(taps,q)
            assert np.array_equal(ix,block.query("Method=='CV' and Wave=='OFDM'").sort_values('Frame').Choice)
            # DFT-LS truncation with the common plug-in equalizer rule.
            F=np.fft.fft(taps,N,axis=1)
            A=F.conj().swapaxes(-1,-2)
            W=np.linalg.solve(A@F+((M+T*L)*q)[:,None,None,None]*np.eye(T),A)
            gain=np.diagonal(W@F,axis1=-2,axis2=-1).real
            for k,wave in enumerate(['OFDM','SC-FDE']):
                pair=block[block.Wave==wave]
                pool=pair[pair.Method=='Pool'].sort_values('Frame')
                cv=pair[pair.Method=='CV'].sort_values('Frame')
                pv=pd.concat([cv[gate],pool[~gate]]).sort_values("Frame")
                pv['Method']='PermCV'
                y=(H@(np.fft.fft(x,axis=1,norm='ortho') if k else x)[...,None])[...,0]+v
                s=(W@y[...,None])[...,0]
                if k:s=np.fft.ifft(s,axis=1,norm='ortho')
                soft=(2*np.sqrt(2)*s/(1-(gain.mean(1,keepdims=True) if k else gain))).transpose(0,2,1)
                ll=np.empty(c.shape);ll[:,:,p[::2]]=soft.real;ll[:,:,p[1::2]]=soft.imag
                e=(decode(ll)!=u).sum(-1)
                ls=pool.copy();ls['Method']='DFT-LS';ls['MSE']=np.mean(abs(H-F)**2,(1,2,3))
                ls['Raw']=((ll<0)!=c).sum((1,2));ls['Err1']=e[:,0];ls['Err2']=e[:,1]
                out.extend([ls,pv])
    pd.concat(out).to_csv('additional.csv',index=False)
if __name__=='__main__': extra()

