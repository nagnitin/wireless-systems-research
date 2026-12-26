function out=run_csi(frames,seed,filename)
% Independent MATLAB counterpart. Requires Communications Toolbox.
if nargin<1, frames=250; end
if nargin<2, seed=101; end
if nargin<3, filename=sprintf('matlab_%d.csv',seed); end
assert(~isfile(filename),'Choose a fresh output filename')
rng(2412,'twister')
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
p=randperm(2*N); M=32;
tags=["ideal","ideal1.5","LS","P0.75","P1.0","P1.5","P2.0","fixed","aware"];
scales=[1 1.5 1 .75 1 1.5 2 1 1];
rows=zeros(frames*3*2*9*T,9); pos=0;
for db=[4 6 8]
 rng(100*seed+db,'twister')
 n=10^(-db/10); q=n*L/M; beta=1/(1+R*q); delta=T*beta*q;
 for f=1:frames
  U=logical(randi([0 1],N,T)); C=ldpcEncode(U,enc);
  D=1-2*double(C(p,:)); X=(D(1:2:end,:)+1i*D(2:2:end,:))/sqrt(2);
  H=fft(cn(R,T,L)/sqrt(R*L),N,3);
  V=sqrt(n)*cn(R,1,N); P=zeros(size(H));
  for t=1:T
   off=(t-1)*4;
   Yp=H(:,t,1+off:8:N)+sqrt(n)*cn(R,1,M);
   z=ifft(Yp,[],3);
   taps=z(:,:,1:L).*reshape(exp(2i*pi*off*(0:L-1)/N),1,1,L);
   P(:,t,:)=fft(taps,N,3);
  end
  for k=1:2
   Z=X; if k==2, Z=fft(X)/sqrt(N); end
   Y=pagemtimes(H,permute(Z,[2 3 1]))+V;
   for j=1:9
    F=beta*P; reg=n;
    if j<=2, F=H; elseif j==3, F=P; elseif j==9, reg=n+delta; end
    W=pagemldivide(pagemtimes(F,'ctranspose',F,'none')+reg*eye(T),pagectranspose(F));
    A=pagemtimes(W,F);
    g=real([reshape(A(1,1,:),N,1),reshape(A(2,2,:),N,1)]);
    powerW=reshape(sum(abs(W).^2,2),T,N).';
    S=reshape(pagemtimes(W,Y),T,N).';
    if k==2
     S=ifft(S)*sqrt(N); g=mean(g,1); powerW=mean(powerW,1);
    end
    variance=g.*(1-g)*scales(j);
    if j==8, variance=variance+delta*powerW; end
    B=2*sqrt(2)*g.*S./max(variance,1e-14);
    ll=zeros(2*N,T); ll(p(1:2:end),:)=real(B); ll(p(2:2:end),:)=imag(B);
    E=logical(ldpcDecode(ll,dec,25))~=U;
    m=ll.*(1-2*double(C)); loss=mean(max(-m,0)+log1p(exp(-abs(m))))/log(2);
    for t=1:T
     pos=pos+1; rows(pos,:)=[seed db f t k j nnz((ll(:,t)<0)~=C(:,t)) nnz(E(:,t)) loss(t)];
    end
   end
  end
 end
end
out=array2table(rows,'VariableNames',{'seed','db','frame','user','wave','model','raw','errors','loss'});
waves=["OFDM","SC-FDE"]; out.wave=reshape(waves(out.wave),[],1);
out.model=reshape(tags(out.model),[],1);
writetable(out,filename)
end
function x=cn(varargin)
x=(randn(varargin{:})+1i*randn(varargin{:}))/sqrt(2);
end
