function out=run_extension
% Matched replay using MATLAB Communications Toolbox.
root=fileparts(mfilename('fullpath')); N=256; T=2;
u=(0:N-1)'; A=sparse([u;mod(13*u+1,N);mod(37*u+2,N)]+1,repmat(u+1,3,1),ones(3*N,1),N,N);
B=speye(N)+sparse(2:N,1:N-1,ones(1,N-1),N,N); Hc=logical([A B]);
enc=ldpcEncoderConfig(Hc); dec=ldpcDecoderConfig(Hc); 
out=readtable(fullfile(root,'reference.csv'),'TextType','string');
ref=out{:,11:15}; out{:,11:15}=nan(size(ref));
methods=["ML","CV","Guard","Perm"];
for seed=601:603
 for R=[4 8 16 32 64]
  data=load(fullfile(root,sprintf('input_%d_%d.mat',seed,R)));
  p=double(data.perm(:));
  for f=1:size(data.U,1)
   U=squeeze(data.U(f,:,:)).'; C=ldpcEncode(U,enc);
   D=1-2*double(C(p,:)); X=(D(1:2:end,:)+1i*D(2:2:end,:))/sqrt(2);
   base=reshape(data.base(f,:,:,:),24,[]);
   V=reshape(squeeze(data.V(f,:,:)).',R,1,N);
   P=permute(squeeze(data.pilot(f,:,:,:)),[2 3 1]);
   rows=find(out.Seed==seed & out.R==R & out.Frame==f-1);
   for row=rows.'
    K=data.(out.Channel(row)); scale=R; if out.Power(row)=="branch", scale=4; end
    h=permute(reshape(K.'*base,24,R,T),[2 3 1])/sqrt(scale);
    db=out.dB(row); n=10^(-db/10); q=n/32;
    H=fft(h,N,3); Z=zeros(R,T,24);
    for t=1:T
     off=(t-1)*4; tones=1+off:8:N;
     phase=reshape(exp(2i*pi*off*(0:23)/N),1,1,24);
     z=ifft(H(:,t,tones)+sqrt(n)*P(:,t,:),[],3);
     Z(:,t,:)=z(:,:,1:24).*phase;
    end
    shuffle=[];
    if out.Method(row)=="Perm"
        draws=data.(sprintf('shuffle%d',db)); shuffle=double(squeeze(draws(f,:,:)));
    end
    [weights,choice]=selectGroup(Z,q,data.threshold,shuffle);
    j=find(methods==out.Method(row)); b=weights(j,:);
    F=fft(Z.*reshape(b,1,1,24),N,3); reg=n+2*q*sum(b);
    sc=out.Wave(row)=="SC-FDE"; tx=X; if sc, tx=fft(X)/sqrt(N); end
    Y=pagemtimes(H,permute(tx,[2 3 1]))+sqrt(n)*V;
    A=pagectranspose(F); G=pagemtimes(A,F); rhs=pagemtimes(A,Y);
    dv=ones(1,T); pred=zeros(T,1,N);
    for it=1:out.Iteration(row)
     W=pagemldivide(G.*dv+reg*eye(T),repmat(eye(T),1,1,N));
     Dg=pagemtimes(W,G);
     gain=real([reshape(Dg(1,1,:),N,1),reshape(Dg(2,2,:),N,1)]);
     linear=reshape(pagemtimes(W,rhs),T,N).';
     if ~sc
        soft=2*sqrt(2)*linear./(1-gain);
     else
        g=mean(gain,1).'; W=W./g; B=Dg./g-eye(T);
        est=ifft(reshape(pagemtimes(W,rhs)-pagemtimes(B,pred),T,N).')*sqrt(N);
        v=mean(sum(abs(B).^2.*dv,2)+reg*sum(abs(pagemtimes(W,A)).^2,2),3).';
        soft=2*sqrt(2)*est./v;
        if it==1
          check=2*sqrt(2)*ifft(linear)*sqrt(N)./(1-g.');
          assert(max(abs(check-soft),[],'all')<1e-7)
        end
        sr=tanh(real(soft)/2); si=tanh(imag(soft)/2);
        pred=permute(fft(sr+1i*si)/sqrt(2*N),[2 3 1]);
        dv=1-(mean(abs(sr)+abs(si),1)/2).^2;
     end
    end
    ll=zeros(2*N,T); ll(p(1:2:end),:)=real(soft); ll(p(2:2:end),:)=imag(soft);
    errors=sum(logical(ldpcDecode(ll,dec,25))~=U,1);
    out{row,11:15}=[choice(j),mean(abs(F-H).^2,'all'),nnz((ll<0)~=C),errors];
   end
  end
  fprintf('Seed %d, R=%d complete\n',seed,R); drawnow
 end
end
diffs=abs(out{:,11:15}-ref);
writetable(out,fullfile(root,'matlab_replay.csv'))
disp(out.Properties.VariableNames(11:15)); disp(sum(diffs>1e-10,1))
assert(all(diffs<1e-10,'all'),'Mismatch in MATLAB replay. Inspect matlab_replay.csv.')
fprintf('PASS %d rows. Maximum MSE difference %.3g\n',height(out),max(diffs(:,2)))
end

function [weights,choice]=selectGroup(Z,q,critical,shuffle)
E=abs(reshape(Z,[],24)).^2; cuts=[0 8 12 16 20];
pass=false; cv=zeros(1,5); ml=cv; B=zeros(5,24);
for j=1:5
    c=cuts(j);
    if c>0
        pass=pass || mean(E(:,1:c),'all')/mean(E(:,c+1:end),'all')>critical(j-1);
    end
    edges=unique([0 c 24]);
    for r=2:numel(edges)
        idx=edges(r-1)+1:edges(r); a=mean(E(:,idx),2);
        v=max(q,(sum(a)-a)/(size(E,1)-1)); u=max(q,mean(a));
        cv(j)=cv(j)+numel(idx)*sum(log(v)+a./v);
        ml(j)=ml(j)+numel(idx)*(log(u)+mean(a)/u);
        B(j,idx)=1-q/u;
    end
end
[~,i]=min(cv); [~,h]=min(ml); g=1; if pass, g=i; end
pm=1;
if ~isempty(shuffle)
 x=mean(E,1); v=cumsum([x;x(shuffle)],2); frac=cuts(2:end)/24;
 score=max((v(:,cuts(2:end))./v(:,end)-frac)./sqrt(frac.*(1-frac)),[],2);
 if nnz(score>=score(1))<=10, pm=i; end
end
ids=[h i g pm]; choice=cuts(ids); weights=B(ids,:);
end
