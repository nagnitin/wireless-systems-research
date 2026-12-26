function summary=dinis_lab2
% Lab 2. Do late echoes help or hurt the receiver?
% Compare 16 and 24 retained taps on identical observations.
% Also test a pilot-only selection rule and a two-group power estimate.
% Run the whole function. Requires MATLAB Communications Toolbox.
N=256; T=2; R=4; M=32; frames=250; seeds=201:203; db=8;
n=10^(-db/10); noiseTap=n/M; tail=[0 .08 1/3];
labels=["LS16","LS24","Switch","GroupMMSE","KnownPDP"];
waves=["OFDM","SC-FDE"]; profiles=["16 only","8% late","33% late"];
folder=fullfile(fileparts(mfilename('fullpath')),['Mismatch_' datestr(now,'yyyymmdd_HHMMSS')]);
assert(~isfolder(folder)); mkdir(folder); disp(folder)
old=rng; restore=onCleanup(@()rng(old)); rng(2412,'twister');
%% Same code and permutation as Lab 1
u=(0:N-1)'; A=sparse([u;mod(13*u+1,N);mod(37*u+2,N)]+1,repmat(u+1,3,1),ones(3*N,1),N,N);
B=speye(N)+sparse(2:N,1:N-1,ones(1,N-1),N,N); Hc=logical([A B]);
enc=ldpcEncoderConfig(Hc); dec=ldpcDecoderConfig(Hc); p=randperm(2*N);
bits=mod(u,3)==0; test=ldpcEncode(bits,enc);
assert(all(mod(double(Hc)*double(test),2)==0));
assert(isequal(bits,logical(ldpcDecode(12*(1-2*double(test)),dec,25))))
rows=zeros(numel(seeds)*frames*3*2*5,10); pos=0;
for seed=seeds
 rng(100*seed+db,'twister')
 for f=1:frames
    U=logical(randi([0 1],N,T)); C=ldpcEncode(U,enc);
    D=1-2*double(C(p,:)); X=(D(1:2:end,:)+1i*D(2:2:end,:))/sqrt(2);
    base=cn(R,T,24); V=sqrt(n)*cn(R,1,N); pilotNoise=sqrt(n)*cn(R,T,M);
    for a=1:3
        %% Channel generator. Same total expected power for every profile.
        r=tail(a); prior=[(1-r)/16 r/8]/R;
        h=base.*reshape(sqrt(repelem(prior,[16 8])),1,1,24);
        H=fft(h,N,3); Z=zeros(R,T,24);
        for t=1:T
            off=(t-1)*4; tones=1+off:8:N;
            phase=reshape(exp(2i*pi*off*(0:23)/N),1,1,24);
            clean=ifft(H(:,t,tones),[],3);
            assert(max(abs(clean(:,:,1:24).*phase-h(:,t,:)),[],'all')<1e-10)
            z=ifft(H(:,t,tones)+pilotNoise(:,t,:),[],3);
            Z(:,t,:)=z(:,:,1:24).*phase;
        end
        %% Pilot-only estimates. Both groups pool all eight links.
        power=[mean(abs(Z(:,:,1:16)).^2,'all') mean(abs(Z(:,:,17:24)).^2,'all')];
        est=max(power-noiseTap,0);
        use24=est(2)>noiseTap; % estimated missed energy exceeds extra LS noise
        weights=[1 0;1 1;1 double(use24);est./(est+noiseTap);prior./(prior+noiseTap)];
        % KnownPDP uses the true group powers only as a reference.
        Y1=pagemtimes(H,permute(X,[2 3 1]))+V;
        Y2=pagemtimes(H,permute(fft(X)/sqrt(N),[2 3 1]))+V;
        for j=1:5
            b=weights(j,:); F=fft(Z.*reshape(repelem(b,[16 8]),1,1,24),N,3);
            mse=mean(abs(F-H).^2,'all'); reg=n;
            if j>=4, reg=n+T*noiseTap*(16*b(1)+8*b(2)); end
            W=pagemldivide(pagemtimes(F,'ctranspose',F,'none')+reg*eye(T),pagectranspose(F));
            G=pagemtimes(W,F); gain=real([reshape(G(1,1,:),N,1),reshape(G(2,2,:),N,1)]);
            for k=1:2
                if k==1, Y=Y1; else, Y=Y2; end
                S=reshape(pagemtimes(W,Y),T,N).'; g=gain;
                if k==2, S=ifft(S)*sqrt(N); g=mean(g,1); end
                soft=2*sqrt(2)*S./max(1-g,1e-12);
                ll=zeros(2*N,T); ll(p(1:2:end),:)=real(soft); ll(p(2:2:end),:)=imag(soft);
                errors=sum(logical(ldpcDecode(ll,dec,25))~=U,1);
                pos=pos+1; rows(pos,:)=[seed f a k j use24 b(2) mse errors];
            end
        end
    end
 end
 fprintf('Completed seed %d\n',seed); drawnow
end
assert(pos==size(rows,1));
trials=array2table(rows,'VariableNames',{'Seed','Frame','Profile','Wave','Method','Use24','LateWeight','MSE','Err1','Err2'});
writetable(trials,fullfile(folder,'frames.csv'))
%% Check the noise penalty and missed energy before interpreting BLER.
summary=table; rates=zeros(3,5,2);
for k=1:2
 for a=1:3
  for j=1:5
   ix=rows(:,3)==a & rows(:,4)==k & rows(:,5)==j;
   e=rows(ix,9:10); mse=mean(rows(ix,8)); expected=[16*noiseTap+tail(a)/R 24*noiseTap];
   if j<=2, assert(abs(mse/expected(j)-1)<.05); end
   rates(a,j,k)=nnz(e)/numel(e);
   line=table(waves(k),profiles(a),labels(j),mean(rows(ix,6)),mse,nnz(e),numel(e),rates(a,j,k),mean(e,'all')/N,...
       'VariableNames',{'Wave','Profile','Method','SwitchRate','MSE','Failed','Words','BLER','BER'});
   summary=[summary;line];
  end
 end
end
writetable(summary,fullfile(folder,'summary.csv')); disp(summary)
fig=figure('Name','Lab 2 | Delay mismatch','Color','w','Position',[120 160 1000 480]);
tiledlayout(1,2); for k=1:2
 nexttile; bar(100*rates(:,:,k)); grid on; ylim([0 105]); xticks(1:3); xticklabels(profiles)
 title(waves(k)); ylabel('Failed words (%)'); xlabel('Channel profile')
end
lg=legend(labels,'Orientation','horizontal'); lg.Layout.Tile='south';
sgtitle('Power in the last eight taps and decoding failures at 8 dB')
exportgraphics(fig,fullfile(folder,'comparison.png'),'Resolution',180)
end
function z=cn(varargin)
z=(randn(varargin{:})+1i*randn(varargin{:}))/sqrt(2);
end