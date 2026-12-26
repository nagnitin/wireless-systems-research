function S=dinis_phase6
% Replay the supplied Python-generated random draws in MATLAB R2024b.
root=fileparts(mfilename('fullpath'));
N=256; T=2; R=4; M=32; seeds=501:505; frames=120; snrs=8;
profiles=["Flat","Cut10","Cut18","FlatCorr","Cut10Corr","Cut10Est","Weak10"];
methods=["Pool","Fixed16","ML","CV","Guard"]; waves=["OFDM","SC-FDE"];
P=ones(7,24); P([2 5 6],1:10)=5.75; P(3,1:18)=5.75; P(7,1:10)=2;
P=P./sum(P,2)/R; L=chol(toeplitz(.7.^(0:3)),'lower');
folder=fullfile(fileparts(mfilename('fullpath')),['Stress_' datestr(now,'yyyymmdd_HHMMSS')]);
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
 rows=zeros(numel(seeds)*frames*7*5*2,12); pos=0;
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
    h=base.*reshape(sqrt(P(a,:)),1,1,24); if ismember(a,[4 5]), h=pagemtimes(L,h); end
    H=fft(h,N,3); Z=zeros(R,T,24);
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
    q=n/M;
    if a==6
        residual=ifft(pilotNoise,[],3);
        q=mean(abs(residual(:,:,25:32)).^2,'all');
    end
    [weights,choice]=selectGroup(Z,q);
    Y1=pagemtimes(H,permute(X,[2 3 1]))+V;
    Y2=pagemtimes(H,permute(fft(X)/sqrt(N),[2 3 1]))+V;
    for j=1:5
     b=weights(j,:); F=fft(Z.*reshape(b,1,1,24),N,3);
     mse=mean(abs(F-H).^2,'all'); delta=T*q*sum(b); reg=M*q+delta;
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
      pos=pos+1; rows(pos,:)=[seed f db a k j mse nnz((ll<0)~=C) errors choice(j) q];
     end
    end
   end
  end
  fprintf('%d dB seed %d complete\n',db,seed); drawnow
 end
 assert(pos==size(rows,1) && all(isfinite(rows),'all'))
 trials=array2table(rows,'VariableNames',{'Seed','Frame','dB','Profile','Wave','Method','MSE','Raw','Err1','Err2','Choice','qhat'});
 writetable(trials,fullfile(folder,sprintf('frames%d.csv',db)))
 for a=1:7
  for k=1:2
   for j=1:5
    ix=rows(:,4)==a & rows(:,5)==k & rows(:,6)==j;
    e=rows(ix,9:10); mse=mean(rows(ix,7));
    r=table(db,profiles(a),waves(k),methods(j),mse,nnz(e),numel(e),nnz(e)/numel(e),mean(e,'all')/N,...
      'VariableNames',{'dB','Profile','Wave','Method','MSE','Failed','Words','BLER','BER'});
    S=[S;r];
   end
  end
 end
end
writetable(S,fullfile(folder,'summary.csv'))
% Validate every record after mapping textual keys to numeric indices.
ref=table;
for seed=seeds
    t=readtable(fullfile(root,sprintf('run_%d_8.csv',seed)),'TextType','string');
    [~,t.Profile]=ismember(t.Profile,profiles);
    [~,t.Wave]=ismember(t.Wave,waves);
    [~,t.Method]=ismember(t.Method,methods);
    ref=[ref;t];
end
keys={'Seed','Frame','dB','Profile','Wave','Method'};
x=sortrows(trials,keys); y=sortrows(ref,keys);
assert(height(x)==42000 && isequal(x{:,keys},y{:,keys}))
audit=table;
for field=["Choice","MSE","Raw","Err1","Err2","qhat"]
    diffval=abs(x.(field)-y.(field));
    audit=[audit;table(field,max(diffval),nnz(diffval>1e-12),'VariableNames',{'Field','MaxAbs','Differences'})];
end
writetable(audit,fullfile(folder,'audit.csv')); disp(audit)
assert(all(audit.Differences==0))
fig=figure('Name','Phase 6 | Channel stress tests','Color','w','Position',[100 100 1160 480]);
tiledlayout(1,2);
for k=1:2
    nexttile; v=reshape(S.BLER(S.Wave==waves(k)),5,7).';
    bar(100*v(:,[2 4 5])); xticks(1:7); xticklabels(profiles); xtickangle(30)
    title(waves(k)); ylabel('Failed codewords (%)'); ylim([0 100]); grid on
end
legend('Fixed 16','Cross-validation','Guarded CV','Location','northwest')
sgtitle('Pilot-based grouping at 8 dB | 1,200 codewords per condition')
exportgraphics(fig,fullfile(folder,'stress.png'),'Resolution',160)
disp('Phase 6 MATLAB replay passed.')
end

function [weights,choice]=selectGroup(Z,q)
E=abs(reshape(Z,8,24)).^2; cuts=[0 8 12 16 20];
% Upper F quantiles for four one-sided tests at family level .05.
critical=[1.398480205809884 1.383543365789591 1.424465478041879 1.595454961459301];
pass=false; cv=zeros(1,5); ml=cv; B=zeros(5,24);
for j=1:5
    c=cuts(j);
    if c>0
        pass=pass || mean(E(:,1:c),'all')/mean(E(:,c+1:end),'all')>critical(j-1);
    end
    edges=unique([0 c 24]);
    for r=2:numel(edges)
        idx=edges(r-1)+1:edges(r); a=mean(E(:,idx),2);
        v=max(q,(sum(a)-a)/7); u=max(q,mean(a));
        cv(j)=cv(j)+numel(idx)*sum(log(v)+a./v);
        ml(j)=ml(j)+numel(idx)*(log(u)+mean(a)/u);
        B(j,idx)=1-q/u;
    end
end
[~,i]=min(cv); [~,h]=min(ml); g=1; if pass, g=i; end
ids=[1 4 h i g]; choice=cuts(ids); weights=B(ids,:);
end
