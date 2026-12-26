function result=corrected_mimo(root)
% root is the extracted original project. No edits to the originals.
base=pwd; src=fullfile(root,'Originals');
tmp=tempname; mkdir(tmp)
guard=onCleanup(@()restore(base,tmp));
s=fileread(fullfile(src,'Test_SC_FDE_mMIMO.m'));
old='err=abs(xn_est-xn)/2;';
assert(numel(strfind(s,old))==4,'Check source version')
s=strrep(s,old,['err=double(real(xn_est)~=real(xn))+' ...
    'double(imag(xn_est)~=imag(xn));']);
s=strrep(s,'Q_X(','q_x(');
stop=strfind(s,'semilogy('); s=s(1:stop(1)-1);
writecopy(fullfile(tmp,'simulate.m'),s)
writecopy(fullfile(tmp,'q_x.m'),fileread(fullfile(src,'Q_X.M')))
cd(tmp)
result=execute();
end
function result=execute()
rng(2412,'twister')
run('simulate.m')
result=struct('dB',EN,'ZF',Pb_ZF,'MRC',Pb_MRC,'EGC',Pb_EGC,'CIB',Pb_CIB);
end
function writecopy(path,s)
fid=fopen(path,'w'); assert(fid>=0)
fprintf(fid,'%s',strrep(s,char(26),'')); fclose(fid);
end
function restore(base,tmp)
cd(base)
rmdir(tmp,'s')
end
