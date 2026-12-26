function summary = dinis_lab1
% LAB 1 | What changes when we have to estimate the channel?
% Run dinis_lab1. Each run saves a new folder beside this file.
% H is truth. P uses only noisy pilots. Only the benchmark knows H.
% BLER is the fraction of decoded words with at least one wrong bit.
% Each user sends 256 information bits per frame. Lower BLER is better.
frames=250; seeds=102:104; snrs=[4 6 8];
N=256; T=2; R=4; L=16; M=32;
waveNames=["OFDM","SC-FDE"];
labels=["Perfect CSI","Pilot LS","Shrinkage","LLR correction","Aware MMSE"];
folder=fullfile(fileparts(mfilename('fullpath')),['CSI_' datestr(now,'yyyymmdd_HHMMSS')]);
assert(~isfolder(folder)); mkdir(folder); disp(folder)
old=rng; cleanup=onCleanup(@()rng(old)); rng(2412,'twister');
%% 1. Reuse the pilot's custom half-rate LDPC code and interleaver
u=(0:N-1)'; A=sparse([u;mod(13*u+1,N);mod(37*u+2,N)]+1,repmat(u+1,3,1),ones(3*N,1),N,N);
B=speye(N)+sparse(2:N,1:N-1,ones(1,N-1),N,N); Hc=logical([A B]);
enc=ldpcEncoderConfig(Hc); dec=ldpcDecoderConfig(Hc); p=randperm(2*N);
bits=mod(u,3)==0; test=ldpcEncode(bits,enc);
assert(all(mod(double(Hc)*double(test),2)==0));
assert(isequal(bits,logical(ldpcDecode(12*(1-2*double(test)),dec,25))))
rows=zeros(numel(seeds)*numel(snrs)*frames*2*5*T,8); pos=0;
for db=snrs
    % Unit symbol energy, data-only Eb/N0. CP and training excluded.
    n=10^(-db/10); q=n*L/M; beta=1/(1+R*q); delta=T*beta*q;
    mse=zeros(1,2);
    for seed=seeds
        rng(100*seed+db,'twister')
        for f=1:frames
            %% 2. Encode, interleave, then put two bits on each QPSK symbol
            U=logical(randi([0 1],N,T)); C=ldpcEncode(U,enc);
            D=1-2*double(C(p,:)); X=(D(1:2:end,:)+1i*D(2:2:end,:))/sqrt(2);
            H=fft(cn(R,T,L)/sqrt(R*L),N,3); V=sqrt(n)*cn(R,1,N);
            %% 3. Learn the 16 paths from 32 known unit pilots per user
            % Separate training block. Users occupy disjoint combs.
            P=zeros(size(H));
            for t=1:T
                off=4*(t-1); tones=1+off:8:N;
                phase=reshape(exp(2i*pi*off*(0:L-1)/N),1,1,L);
                if f==1
                    clean=ifft(H(:,t,tones),[],3);
                    assert(max(abs(fft(clean(:,:,1:L).*phase,N,3)-H(:,t,:)),[],'all')<1e-10)
                end
                z=ifft(H(:,t,tones)+sqrt(n)*cn(R,1,M),[],3);
                P(:,t,:)=fft(z(:,:,1:L).*phase,N,3);
            end
            mse=mse+[mean(abs(P-H).^2,'all'),mean(abs(beta*P-H).^2,'all')];
            %% 4. Each receiver sees exactly the same data and noise
            for k=1:2
                Z=X; if k==2, Z=fft(X)/sqrt(N); end
                Y=pagemtimes(H,permute(Z,[2 3 1]))+V;
                for j=1:5
                    % Shrink noisy estimates with the known channel prior.
                    F=beta*P; reg=n;
                    if j==1, F=H; elseif j==2, F=P; elseif j==5, reg=n+delta; end
                    W=pagemldivide(pagemtimes(F,'ctranspose',F,'none')+reg*eye(T),pagectranspose(F));
                    G=pagemtimes(W,F);
                    g=real([reshape(G(1,1,:),N,1),reshape(G(2,2,:),N,1)]);
                    w=reshape(sum(abs(W).^2,2),T,N).'; S=reshape(pagemtimes(W,Y),T,N).';
                    if k==2, S=ifft(S)*sqrt(N); g=mean(g,1); w=mean(w,1); end
                    %% 5. LLR sign gives a bit decision, magnitude gives confidence
                    v=g.*(1-g); if j==4, v=v+delta*w; end
                    b=2*sqrt(2)*g.*S./max(v,1e-14);
                    ll=zeros(2*N,T); ll(p(1:2:end),:)=real(b); ll(p(2:2:end),:)=imag(b);
                    if j==3, hard=ll<0; elseif j==4, assert(isequal(hard,ll<0)); end
                    E=logical(ldpcDecode(ll,dec,25))~=U;
                    for t=1:T
                        pos=pos+1; rows(pos,:)=[seed db f t k j nnz((ll(:,t)<0)~=C(:,t)) nnz(E(:,t))];
                    end
                end
            end
        end
        fprintf('Completed %d dB, seed %d\n',db,seed); drawnow
    end
    mse=mse/(frames*numel(seeds)); disp(mse)
    assert(all(abs(mse./[q beta*q]-1)<0.06),'Check channel and pilot scaling')
end
%% 6. Save paired outcomes and compare decoded blocks
assert(pos==size(rows,1));
trials=array2table(rows,'VariableNames',{'Seed','dB','Frame','User','Wave','Receiver','RawErrors','InfoErrors'});
trials.Wave=reshape(waveNames(trials.Wave),[],1); trials.Receiver=reshape(labels(trials.Receiver),[],1);
writetable(trials,fullfile(folder,'trials.csv'))
summary=table; rates=zeros(3,5,2);
for k=1:2
    for j=1:5
        for ii=1:numel(snrs)
            ix=rows(:,5)==k & rows(:,6)==j & rows(:,2)==snrs(ii);
            e=rows(ix,8); total=numel(e); assert(total==frames*T*numel(seeds));
            rates(ii,j,k)=nnz(e)/total;
            r=table(waveNames(k),labels(j),snrs(ii),total,nnz(e),rates(ii,j,k),mean(e)/N,...
                'VariableNames',{'Wave','Receiver','dB','Words','Failed','BLER','BER'});
            summary=[summary;r];
        end
    end
end
writetable(summary,fullfile(folder,'summary.csv')); disp(summary(summary.dB==8,:))
fig=figure('Name','Lab 1 | Channel estimation','Color','w','Position',[120 160 1000 480]);
tiledlayout(1,2); for k=1:2
    nexttile; plot(snrs,100*rates(:,:,k),'-o','LineWidth',1.7); grid on
    title(waveNames(k)); xlabel('Data E_b/N_0 (dB)'); ylabel('Failed words (%)'); ylim([0 103]); xticks(snrs)
end
lg=legend(labels,'Orientation','horizontal'); lg.Layout.Tile='south';
sgtitle('How much does channel estimation cost?  |  2 x 4 MIMO, LDPC, QPSK')
exportgraphics(fig,fullfile(folder,'comparison.png'),'Resolution',180)
disp('Lab 1 checks passed. See summary.csv and trials.csv.')
end
function z=cn(varargin)
z=(randn(varargin{:})+1i*randn(varargin{:}))/sqrt(2);
end
