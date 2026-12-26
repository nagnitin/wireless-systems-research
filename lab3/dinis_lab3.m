function S=dinis_lab3
% Lab 3 | Separate tap weighting, reported confidence and detector design.
% 2 users, 4 antennas, 32 pilots each, QPSK and the Lab 1 LDPC code.
% All methods see identical data and pilots within each channel profile.
N=256; T=2; R=4; M=32; seeds=301:303; frames=120; snrs=[6 8 10];
profiles=["Split12","Split16","Split20","Exponential","Uniform"];
methods=["Switch","Pooled","GroupBasic","GroupLLR","GroupFull","KnownPDP"];
waves=["OFDM","SC-FDE"]; P=zeros(5,24);
% First three channels have 8 percent power after the TRUE boundary.
for i=1:3
 c=8+4*i; P(i,1:c)=.92/c; P(i,c+1:end)=.08/(24-c);
end
P(4,:)=exp(-(0:23)/5); P(5,:)=1; P=P./sum(P,2)/R;
assert(max(abs(R*sum(P,2)-1))<1e-12)
folder=fullfile(fileparts(mfilename('fullpath')),['Robust_' datestr(now,'yyyymmdd_HHMMSS')]);
assert(~isfolder(folder)); mkdir(folder); disp(folder)
old=rng; guard=onCleanup(@()rng(old)); rng(2412,'twister');
u=(0:N-1)'; A=sparse([u;mod(13*u+1,N);mod(37*u+2,N)]+1,repmat(u+1,3,1),ones(3*N,1),N,N);
B=speye(N)+sparse(2:N,1:N-1,ones(1,N-1),N,N); Hc=logical([A B]);
enc=ldpcEncoderConfig(Hc); dec=ldpcDecoderConfig(Hc); p=randperm(2*N);
bits=mod(u,3)==0; test=ldpcEncode(bits,enc);
assert(all(mod(double(Hc)*double(test),2)==0));
assert(isequal(bits,logical(ldpcDecode(12*(1-2*double(test)),dec,25))))
S=table; rates=zeros(3,6,5,2);
for ii=1:numel(snrs)
 db=snrs(ii); n=10^(-db/10); q=n/M;
 rows=zeros(numel(seeds)*frames*5*6*2,10); pos=0;
 for seed=seeds
  rng(100*seed+db,'twister')
  for f=1:frames
   U=logical(randi([0 1],N,T)); C=ldpcEncode(U,enc);
   D=1-2*double(C(p,:)); X=(D(1:2:end,:)+1i*D(2:2:end,:))/sqrt(2);
   base=cn(R,T,24); V=sqrt(n)*cn(R,1,N); pilotNoise=sqrt(n)*cn(R,T,M);
   for a=1:5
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
    %% Estimate tap powers using pilots alone. Always split after 16.
    power=reshape(mean(abs(Z).^2,[1 2]),1,24);
    est=max([mean(power(1:16)) mean(power(17:24))]-q,0);
    pooled=max(mean(power)-q,0); group=repelem(est./(est+q),[16 8]);
    weights=[ones(1,16) double(est(2)>q)*ones(1,8); pooled/(pooled+q)*ones(1,24);...
             group; group; group; P(a,:)./(P(a,:)+q)];
    Y1=pagemtimes(H,permute(X,[2 3 1]))+V;
    Y2=pagemtimes(H,permute(fft(X)/sqrt(N),[2 3 1]))+V;
    for j=1:6
     b=weights(j,:); F=fft(Z.*reshape(b,1,1,24),N,3);
     mse=mean(abs(F-H).^2,'all'); delta=T*q*sum(b); reg=n;
     if ismember(j,[2 5 6]), reg=n+delta; end
     W=pagemldivide(pagemtimes(F,'ctranspose',F,'none')+reg*eye(T),pagectranspose(F));
     G=pagemtimes(W,F); gain=real([reshape(G(1,1,:),N,1),reshape(G(2,2,:),N,1)]);
     w2=reshape(sum(abs(W).^2,2),T,N).';
     for k=1:2
      if k==1, Y=Y1; else, Y=Y2; end
      xhat=reshape(pagemtimes(W,Y),T,N).'; g=gain; w=w2;
      if k==2, xhat=ifft(xhat)*sqrt(N); g=mean(g,1); w=mean(w,1); end
      % j=4 corrects only the LLR variance on the unchanged filter.
      v=g.*(1-g); if j==4, v=v+delta*w; end
      soft=2*sqrt(2)*g.*xhat./max(v,1e-14);
      ll=zeros(2*N,T); ll(p(1:2:end),:)=real(soft); ll(p(2:2:end),:)=imag(soft);
      if j==3, hard(:,:,k)=ll<0; elseif j==4, assert(isequal(hard(:,:,k),ll<0)); end
      errors=sum(logical(ldpcDecode(ll,dec,25))~=U,1);
      pos=pos+1; rows(pos,:)=[seed f db a k j mse nnz((ll<0)~=C) errors];
     end
    end
   end
  end
  fprintf('%d dB seed %d complete\n',db,seed); drawnow
 end
 assert(pos==size(rows,1) && all(isfinite(rows),'all'))
 trials=array2table(rows,'VariableNames',{'Seed','Frame','dB','Profile','Wave','Method','MSE','Raw','Err1','Err2'});
 writetable(trials,fullfile(folder,sprintf('frames%d.csv',db)))
 for a=1:5
  for k=1:2
   for j=1:6
    ix=rows(:,4)==a & rows(:,5)==k & rows(:,6)==j;
    e=rows(ix,9:10); mse=mean(rows(ix,7)); rates(ii,j,a,k)=nnz(e)/numel(e);
    if j==6, assert(abs(mse/(q*sum(P(a,:)./(P(a,:)+q)))-1)<.06); end
    r=table(db,profiles(a),waves(k),methods(j),mse,nnz(e),numel(e),nnz(e)/numel(e),mean(e,'all')/N,...
      'VariableNames',{'dB','Profile','Wave','Method','MSE','Failed','Words','BLER','BER'});
    S=[S;r];
   end
  end
 end
end
writetable(S,fullfile(folder,'summary.csv'))
fig=figure('Name','Lab 3 | Receiver robustness','Color','w','Position',[80 100 1150 570]);
tiledlayout(2,5,'TileSpacing','compact');
for k=1:2
 for a=1:5
  nexttile; plot(snrs,100*rates(:,:,a,k),'-o','LineWidth',1.3); grid on; ylim([0 102]); xticks(snrs)
  if k==1, title(profiles(a)); else, xlabel('E_b/N_0 (dB)'); end
  if a==1, ylabel(waves(k)+" failures (%)"); end
 end
end
lg=legend(methods,'Orientation','horizontal'); lg.Layout.Tile='south';
sgtitle('Block error rate with a fixed 16 + 8 receiver partition')
exportgraphics(fig,fullfile(folder,'robustness.png'),'Resolution',170)
end
function z=cn(varargin)
z=(randn(varargin{:})+1i*randn(varargin{:}))/sqrt(2);
end