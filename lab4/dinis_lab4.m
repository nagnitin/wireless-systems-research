function S=dinis_lab4
% Replay the supplied Python-generated random draws in MATLAB R2024b.
root=fileparts(mfilename('fullpath'));
N=256; T=2; R=4; M=32; seeds=401:403; frames=120; snrs=[7 8 9];
profiles=["Ratio12","Ratio16","Ratio20","Tail12","Tail20","Exponential","Uniform"];
methods=["Pooled","Fixed16","Adaptive","KnownPDP"]; waves=["OFDM","SC-FDE"];
P=ones(7,24);
for i=1:3, P(i,1:8+4*i)=5.75; end
P(4,:)=[.92/12*ones(1,12),.08/12*ones(1,12)];
P(5,:)=[.92/20*ones(1,20),.08/4*ones(1,4)];
P(6,:)=exp(-(0:23)/5); P=P./sum(P,2)/R;
folder=fullfile(fileparts(mfilename('fullpath')),['Adaptive_' datestr(now,'yyyymmdd_HHMMSS')]);
assert(~isfolder(folder)); mkdir(folder); disp(folder)
old=rng; guard=onCleanup(@()rng(old)); rng(2412,'twister');
u=(0:N-1)'; A=sparse([u;mod(13*u+1,N);mod(37*u+2,N)]+1,repmat(u+1,3,1),ones(3*N,1),N,N);
B=speye(N)+sparse(2:N,1:N-1,ones(1,N-1),N,N); Hc=logical([A B]);
enc=ldpcEncoderConfig(Hc); dec=ldpcDecoderConfig(Hc); 
bits=mod(u,3)==0; test=ldpcEncode(bits,enc);
assert(all(mod(double(Hc)*double(test),2)==0));
assert(isequal(bits,logical(ldpcDecode(12*(1-2*double(test)),dec,25))))
S=table; 
for ii=1:numel(snrs)
 db=snrs(ii); n=10^(-db/10); q=n/M;
 rows=zeros(numel(seeds)*frames*7*4*2,12); pos=0;
 for seed=seeds
  data=load(fullfile(root,sprintf('input_%d_%d.mat',seed,db)));
  p=double(data.perm(:));
  for f=1:frames
   U=squeeze(data.U(f,:,:)).'; C=ldpcEncode(U,enc);
   D=1-2*double(C(p,:)); X=(D(1:2:end,:)+1i*D(2:2:end,:))/sqrt(2);
   base=permute(squeeze(data.base(f,:,:,:)),[2 3 1]);
   V=reshape(squeeze(data.V(f,:,:)).',R,1,N);
   pilotNoise=permute(squeeze(data.pilot(f,:,:,:)),[2 3 1]);
   for a=1:7
    h=base.*reshape(sqrt(P(a,:)),1,1,24); H=fft(h,N,3); Z=zeros(R,T,24);
    for t=1:T
     off=(t-1)*4; tones=1+off:8:N;
     phase=reshape(exp(2i*pi*off*(0:23)/N),1,1,24);
     if f==1
      clean=ifft(H(:,t,tones),[],3);
      assert(max(abs(clean(:,:,1:24).*phase-h(:,t,:)),[],'all')<1e-10)
     end
     z=ifft(H(:,t,tones)+pilotNoise(:,t,:),[],3);
     Z(:,t,:)=z(:,:,1:24).*phase;
    end
    t0=tic;
    [b0,b16,ba,choice]=selectGroup(Z,q);
    elapsed=1e6*toc(t0);
    weights=[b0;b16;ba;P(a,:)./(P(a,:)+q)];
    Y1=pagemtimes(H,permute(X,[2 3 1]))+V;
    Y2=pagemtimes(H,permute(fft(X)/sqrt(N),[2 3 1]))+V;
    for j=1:4
     b=weights(j,:); F=fft(Z.*reshape(b,1,1,24),N,3);
     mse=mean(abs(F-H).^2,'all'); delta=T*q*sum(b); reg=n+delta;
     W=pagemldivide(pagemtimes(F,'ctranspose',F,'none')+reg*eye(T),pagectranspose(F));
     G=pagemtimes(W,F); gain=real([reshape(G(1,1,:),N,1),reshape(G(2,2,:),N,1)]);
     w2=reshape(sum(abs(W).^2,2),T,N).';
     for k=1:2
      if k==1, Y=Y1; else, Y=Y2; end
      xhat=reshape(pagemtimes(W,Y),T,N).'; g=gain; w=w2;
      if k==2, xhat=ifft(xhat)*sqrt(N); g=mean(g,1); w=mean(w,1); end
      v=g.*(1-g);
      soft=2*sqrt(2)*g.*xhat./max(v,1e-14);
      ll=zeros(2*N,T); ll(p(1:2:end),:)=real(soft); ll(p(2:2:end),:)=imag(soft);
      errors=sum(logical(ldpcDecode(ll,dec,25))~=U,1);
      pos=pos+1; rows(pos,:)=[seed f db a k j mse nnz((ll<0)~=C) errors choice elapsed];
     end
    end
   end
  end
  fprintf('%d dB seed %d complete\n',db,seed); drawnow
 end
 assert(pos==size(rows,1) && all(isfinite(rows),'all'))
 trials=array2table(rows,'VariableNames',{'Seed','Frame','dB','Profile','Wave','Method','MSE','Raw','Err1','Err2','Choice','Fit_us'});
 writetable(trials,fullfile(folder,sprintf('frames%d.csv',db)))
 for a=1:7
  for k=1:2
   for j=1:4
    ix=rows(:,4)==a & rows(:,5)==k & rows(:,6)==j;
    e=rows(ix,9:10); mse=mean(rows(ix,7));
    if j==4, assert(abs(mse/(q*sum(P(a,:)./(P(a,:)+q)))-1)<.06); end
    r=table(db,profiles(a),waves(k),methods(j),mse,nnz(e),numel(e),nnz(e)/numel(e),mean(e,'all')/N,...
      'VariableNames',{'dB','Profile','Wave','Method','MSE','Failed','Words','BLER','BER'});
    S=[S;r];
   end
  end
 end
end
writetable(S,fullfile(folder,'summary.csv'))
% Compare against bundled Python/C++ output, retaining any decoder differences.
ref=readtable(fullfile(root,'summary.csv'),'TextType','string');
keys={'dB','Profile','Wave','Method'};
ref=sortrows(ref,keys); S=sortrows(S,keys);
assert(all(S.dB==ref.dB & S.Profile==ref.Profile & S.Wave==ref.Wave & S.Method==ref.Method))
assert(max(abs(S.MSE-ref.MSE))<1e-10)
disp(S(S.dB==8,:))
fprintf('Rows with different failure counts = %d of %d\n',nnz(S.Failed~=ref.Failed),height(S))
for db=snrs
    actual=readtable(fullfile(folder,sprintf('frames%d.csv',db)));
    for seed=seeds
        expected=readtable(fullfile(root,sprintf('run_%d_%d.csv',seed,db)),'TextType','string');
        expected=expected(expected.Method=="Adaptive" & expected.Wave=="OFDM",:);
        for a=1:7
            x=sortrows(actual(actual.Seed==seed & actual.Profile==a & actual.Wave==1 & actual.Method==3,:),'Frame');
            y=sortrows(expected(expected.Profile==profiles(a),:),'Frame');
            assert(isequal(x.Choice,y.Choice))
            assert(max(abs(x.MSE-y.MSE))<1e-10)
        end
    end
end
disp('All adaptive cuts and channel MSE checks passed.')
end

function [pool,fixed,adaptive,choice]=selectGroup(Z,q)
% One held-out link in each fold. Fit only from pilot observations.
E=abs(reshape(Z,8,24)).^2;
cuts=[0 8 12 16 20]; scores=zeros(1,5); B=zeros(5,24);
for j=1:5
    edges=unique([0 cuts(j) 24]);
    for r=2:numel(edges)
        idx=edges(r-1)+1:edges(r);
        a=mean(E(:,idx),2);
        v=max(q,(sum(a)-a)/7);
        scores(j)=scores(j)+numel(idx)*sum(log(v)+a./v);
        B(j,idx)=1-q/max(q,mean(a));
    end
end
[~,i]=min(scores);
choice=cuts(i); pool=B(1,:); fixed=B(4,:); adaptive=B(i,:);
end
