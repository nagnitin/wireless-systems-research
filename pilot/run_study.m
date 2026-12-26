function results=run_study(frames,seed,filename)
% Paired coded QPSK uplink. MATLAB R2024b with Communications Toolbox.
if nargin<1, frames=200; end
if nargin<2, seed=2412; end
if nargin<3, filename='rerun.csv'; end
validateattributes(frames,{'numeric'},{'integer','positive','scalar'})
rng(seed,'twister')
N=256; T=2; R=4; L=16;
% Sparse systematic repeat-accumulate code, not a standard LDPC profile.
% Three distinct checks per data bit. Dual-diagonal parity part.
a=(0:N-1)';
Hc=logical([sparse([a;mod(13*a+1,N);mod(37*a+2,N)]+1,...
 repmat(a+1,3,1),ones(3*N,1),N,N), speye(N)+sparse(2:N,1:N-1,ones(1,N-1),N,N)]);
enc=ldpcEncoderConfig(Hc); dec=ldpcDecoderConfig(Hc);
u=logical(mod(a,3)==0); c=ldpcEncode(u,enc);
assert(all(mod(double(Hc)*double(c),2)==0))
assert(isequal(logical(ldpcDecode(12*(1-2*double(c)),dec,25)),u))
p=randperm(2*N); grid=[-4 -2 0 2 4]; results=table;
for db=grid
 n0=10^(-db/10); % unit symbol energy, 2 coded bits, rate 1/2
 err=zeros(2,2); bad=err; raw=zeros(2,1);
 for b=1:frames
  U=randi([0 1],N,T,'int8')>0; C=ldpcEncode(U,enc); D=double(C(p,:));
  X=((1-2*D(1:2:end,:))+1i*(1-2*D(2:2:end,:)))/sqrt(2);
  G=fft((randn(R,T,L)+1i*randn(R,T,L))/sqrt(2*R*L),N,3);
  V=sqrt(n0/2)*(randn(R,1,N)+1i*randn(R,1,N));
  W=pagemldivide(pagemtimes(G,'ctranspose',G,'none')+n0*eye(T),pagectranspose(G));
  A=pagemtimes(W,G);
  gain=real([reshape(A(1,1,:),N,1),reshape(A(2,2,:),N,1)]);
  for k=1:2
   Z=X; g=gain;
   if k==2, Z=fft(X)/sqrt(N); g=mean(gain,1); end
   Y=pagemtimes(G,permute(Z,[2 3 1]))+V;
   S=reshape(pagemtimes(W,Y),T,N).';
   if k==2, S=ifft(S)*sqrt(N); end
   % Unbiased estimate S/g with complex residual variance (1-g)/g.
   B=2*sqrt(2)*S./max(1-g,1e-12);
   llr=zeros(2*N,T); llr(p(1:2:end),:)=real(B); llr(p(2:2:end),:)=imag(B);
   raw(k)=raw(k)+nnz((llr<0)~=C);
   for j=1:2
    scale=[1 1.5];
    fail=logical(ldpcDecode(llr/scale(j),dec,25))~=U;
    err(k,j)=err(k,j)+nnz(fail); bad(k,j)=bad(k,j)+nnz(any(fail,1));
   end
  end
 end
 for k=1:2
  names=["OFDM","SC-FDE"];
  for j=1:2
   row=table(seed,frames,db,names(k),scale(j),raw(k),err(k,j),bad(k,j),...
    raw(k)/(frames*T*2*N),err(k,j)/(frames*T*N),bad(k,j)/(frames*T),...
    'VariableNames',{'Seed','Frames','EbN0dB','Waveform','VarianceFactor','RawErrors','InfoErrors','FailedWords','RawBER','BER','BLER'});
   results=[results;row]; %#ok<AGROW>
  end
 end
 disp(results(end-3:end,:))
end
writetable(results,filename)
end
