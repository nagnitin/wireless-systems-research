from experiment import *
from scipy.io import savemat
import sys
keep=int(sys.argv[1]) if len(sys.argv)>1 else 4
assert 1<=keep<=40
for seed in range(601,604):
 for r in [4,8,16,32,64]:
    rng=np.random.default_rng([seed,r])
    def cn(*shape):return ((rng.standard_normal(shape)+1j*rng.standard_normal(shape))/np.sqrt(2))[:keep]
    U=rng.integers(2,size=(40,2,N))[:keep].astype(bool)
    data=dict(U=U,base=cn(40,24,r,T),V=cn(40,N,r),pilot=cn(40,M,r,T),perm=p+1,threshold=critical(r))
    for name in ['Flat','Step','A','C']:data[name]=profile(name)
    if r==4:
        for db in [6,8,10]:
            data['shuffle'+str(db)]=(1+np.random.default_rng([seed,db,99]).random((keep,199,24)).argsort(-1)).astype('uint8')
    savemat(f'input_{seed}_{r}.mat',data)
ref=pd.concat([pd.read_csv(f'{j}_{s}.csv.gz') for j in ['array','stress'] for s in range(601,604)])
ref[ref.Frame<keep].iloc[:,:15].to_csv('reference.csv',index=False)
