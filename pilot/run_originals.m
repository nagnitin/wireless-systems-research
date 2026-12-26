function run_originals
% Run from project root. Temporary copies normalize helper case and DOS EOF.
base=pwd; tmp=tempname; mkdir(tmp)
old=get(groot,'defaultFigureVisible');
guard=onCleanup(@()restore(base,tmp,old));
set(groot,'defaultFigureVisible','off')
names={'Combin.m','Rect.m','Q_X.M','Test_OFDM.m','Test_SC_FDE.m','Test_SC_FDE_mMIMO.m'};
for i=1:numel(names)
 name=names{i}; s=fileread(fullfile(base,'Originals',name));
 if i<4, name=lower(name); end
 s=strrep(strrep(s,char(26),''),'Q_X(','q_x(');
 s=strrep(s,"CHANNEL='REAL'","CHANNEL='XTAP'");
 s=char(strrep(s,'pause,clf;','clf;'));
 fid=fopen(fullfile(tmp,name),'w'); fprintf(fid,'%s',s); fclose(fid);
end
cd(tmp)
for i=4:6
 execute_one(names{i},base)
end
end
function execute_one(script,base)
rng(2412,'twister')
run(script)
if exist('Pb_ZF','var')
 writematrix([EN(:),mean(Pb_ZF,2)],fullfile(base,[script(1:end-2) '_ZF.csv']))
else
 writematrix([EN(:),Pb],fullfile(base,[script(1:end-2) '.csv']))
end
end
function restore(base,tmp,old)
cd(base); set(groot,'defaultFigureVisible',old)
if isfolder(tmp), rmdir(tmp,'s'); end
end

