from scipy.io import loadmat
from pathlib import Path
import numpy as np,pandas as pd
import os
os.chdir(Path(__file__).resolve().parent)
checks=0
for file in sorted(Path('.').glob('input_*.mat')):
    data=loadmat(file)
    seed,db=map(int,file.stem.split('_')[1:])
    df=pd.read_csv(f'run_{seed}_{db}.csv')
    q=10**(-db/10)/32
    for name,rows in df.groupby('Profile'):
        P=np.ones(24)
        if name.startswith('Ratio'): P[:int(name[-2:])]=5.75
        if name.startswith('Tail'):
            k=int(name[-2:]);P[:k]=.92/k;P[k:]=.08/(24-k)
        if name=='Exponential':P=np.exp(-np.arange(24)/5)
        P=P/(4*P.sum())
        h=data['base']*np.sqrt(P)[None,:,None,None]
        # Derive taps directly, bypassing the frequency-domain pilot sampling.
        z=h+np.fft.ifft(data['pilot'],axis=1)[:,:24]*np.exp(2j*np.pi*np.arange(24)[:,None,None]*np.array([0,4])/256)
        e=abs(z.reshape(120,24,8))**2
        costs=[];bs=[]
        for cut in [0,8,12,16,20]:
            cost=np.zeros(120);b=np.zeros((120,24))
            for lo,hi in ([(0,cut),(cut,24)] if cut else [(0,24)]):
                obs=e[:,lo:hi]
                for j in range(8):
                    var=np.maximum(q,np.delete(obs,j,axis=2).mean((1,2)))
                    cost+=((np.log(var[:,None])+obs[:,:,j]/var[:,None])).sum(1)
                r=np.maximum(0,obs.mean((1,2))-q)
                b[:,lo:hi]=(r/(r+q))[:,None]
            costs.append(cost);bs.append(b)
        idx=np.argmin(costs,0)
        a=rows.query("Method=='Adaptive' and Wave=='OFDM'").sort_values('Frame')
        assert np.array_equal(np.array([0,8,12,16,20])[idx],a.Choice)
        b=np.stack(bs)[idx,np.arange(120)]
        np.testing.assert_allclose((abs(b[:,:,None,None]*z-h)**2).sum(1).mean((1,2)),a.MSE,atol=1e-12)
        checks+=len(a)
assert checks==7560
print('Validated',checks,'selections and adaptive MSE values')
