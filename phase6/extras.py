from simulate import *
from scipy.io import savemat
for seed in range(501,506):
    rng=np.random.default_rng([seed,8])
    def noise(*shape):return (rng.standard_normal(shape)+1j*rng.standard_normal(shape))/np.sqrt(2)
    u=rng.integers(2,size=(120,T,N))
    n=10**(-.8)
    savemat(f'input_{seed}_8.mat',dict(U=u.astype(bool),perm=p+1,base=noise(120,L,R,T),V=noise(120,N,R)*np.sqrt(n),pilot=noise(120,M,R,T)*np.sqrt(n)))
