function run_external_benchmark(runId)
if nargin<1,runId='external001';end
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')));
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);
assert(~isfolder(out),'Preserve existing external runs: choose a new runId.');mkdir(out);
diary(fullfile(out,'diary.log'));cleanup=onCleanup(@()diary('off'));
protocol=jsondecode(fileread(fullfile(root,'config','external_protocol.json')));
M=jsondecode(fileread(fullfile(root,'data','external','ehb_monotone_models.json')));
S=study_signature(root,{'config/external_protocol.json','data/external/ehb_monotone_models.json','code/run_external_benchmark.m'});S.external_protocol=sha(fullfile(root,'config','external_protocol.json'));
S.external_models=sha(fullfile(root,'data','external','ehb_monotone_models.json'));
S.external_code=sha(mfilename('fullpath')+".m");write_json(fullfile(out,'signature.json'),S);
env=struct('matlab',version,'release',version('-release'),'threads',maxNumCompThreads,'seed',20261013,'started',char(datetime('now','TimeZone','Asia/Shanghai')),'scope','Actual MATLAB execution; synthetic measure and fitted experimental load-displacement curves; dimensionless functional');
write_json(fullfile(out,'environment.json'),env);rng(env.seed,'twister');
cy=measure(129);fineCy=measure(257);groups=unique(string({M.curves.group}),'stable');rr={};sr={};k=0;
archives=cell(2,1);budgets=[64,256];
for b=1:2,[G,details]=build_archive(cy,budgets(b),'geometry',struct([]));archives{b}=G;save(fullfile(out,sprintf('archive_%d.mat',budgets(b))),'G','details','-v7');end
for g=1:numel(groups)
 ids=find(string({M.curves.group})==groups(g));assert(numel(ids)==2);X=M.curves(ids(1));Y=M.curves(ids(2));dmax=min(X.domain_max_mm,Y.domain_max_mm);
 A=curve(X,33,dmax);B=curve(Y,33,dmax);A65=curve(X,65,dmax);B65=curve(Y,65,dmax);
 a=damage_values(A,cy)*1e7;b=damage_values(B,cy)*1e7;truth=a-b;
 a65=damage_values(A65,cy)*1e7;b65=damage_values(B65,cy)*1e7;
 af=damage_values(A,fineCy)*1e7;bf=damage_values(B,fineCy)*1e7;
 sr{g}=struct('group',groups(g),'sample_A',string(X.sample_id),'sample_B',string(Y.sample_id),'common_max_mm',dmax,'J_A_33_129',a,'J_B_33_129',b,'difference_33_129',truth,'difference_65_129',a65-b65,'difference_33_257',af-bf,'knots_change_normalized',abs((a65-b65)-truth)/(a+b),'measure_change_normalized',abs((af-bf)-truth)/(a+b),'knots_sign_agrees',sign(a65-b65)==sign(truth),'measure_sign_agrees',sign(af-bf)==sign(truth));
 for j=1:2
  G=archives{j};tt=tic;Q=interval_bounds(A,B,G);ti=toc(tt);tt=tic;[lo,hi,info]=sharp_box_bounds(A,B,G);ts=toc(tt);
  L=[Q.lower,sum(G(:,5).*lo)-Q.padding]*1e7;U=[Q.upper,sum(G(:,5).*hi)+Q.padding]*1e7;
  violation=max([L-truth,truth-U,0])/(a+b);resolved=L>0|U<0;wrong=any((L>0 & truth<=0)|(U<0 & truth>=0));
  witness=0;count=0;
  for ii=0:4
   for jj=0:4
    u=min(G(:,2),max(G(:,1),G(:,1)+(G(:,2)-G(:,1))*ii/4));v=min(G(:,4),max(G(:,3),G(:,3)+(G(:,4)-G(:,3))*jj/4));
    if ii==4,u=G(:,2);end;if jj==4,v=G(:,4);end;ok=u<=v;
    p=fatigue_phi(response_range(A,u(ok),v(ok)));q=fatigue_phi(response_range(B,u(ok),v(ok)));h=p-q;
    e=max([lo(ok)-h,h-hi(ok),zeros(sum(ok),1)],[],2)./max(p+q,realmin);witness=max(witness,max(e));count=count+numel(e);
   end
  end
  k=k+1;rr{k}=struct('group',groups(g),'boxes',size(G,1),'J_A',a,'J_B',b,'difference',truth,'separate_lower',L(1),'separate_upper',U(1),'standard_lower',L(2),'standard_upper',U(2),'shared_lower',L(3),'shared_upper',U(3),'sharp_lower',L(4),'sharp_upper',U(4),'separate_width',(U(1)-L(1))/b,'standard_width',(U(2)-L(2))/b,'shared_width',(U(3)-L(3))/b,'sharp_width',(U(4)-L(4))/b,'separate_resolved',resolved(1),'standard_resolved',resolved(2),'shared_resolved',resolved(3),'sharp_resolved',resolved(4),'wrong_sign',wrong,'violation_normalized',violation,'witness_violation',witness,'witness_count',count,'interval_seconds',ti,'sharp_seconds',ts,'root_warning_boxes',sum(info.rootWarnings>0),'passed',violation<=protocol.acceptance.aggregate_normalized_tolerance&&witness<=1e-10&&~wrong);
  save(fullfile(out,sprintf('case_%s_%d.mat',groups(g),budgets(j))),'A','B','G','Q','lo','hi','info','truth','L','U','-v7');fprintf('%s %d passed=%d width=%.6g\n',groups(g),budgets(j),rr{k}.passed,rr{k}.sharp_width);
 end
end
T=struct2table([rr{:}]);V=struct2table([sr{:}]);writetable(T,fullfile(out,'query_results.csv'));writetable(V,fullfile(out,'sensitivity.csv'));
save(fullfile(out,'reference_measures.mat'),'cy','fineCy','-v7');
summary=struct('queries',height(T),'source_specimens',numel(M.curves),'parameter_groups',numel(groups),'all_passed',all(T.passed),'maximum_containment_violation',max(T.violation_normalized),'maximum_witness_violation',max(T.witness_violation),'wrong_sign_count',sum(T.wrong_sign),'max_knot_change_normalized',max(V.knots_change_normalized),'max_measure_change_normalized',max(V.measure_change_normalized),'physical_fatigue_validation',false,'machine_certified',false,'completed',char(datetime('now','TimeZone','Asia/Shanghai')));write_json(fullfile(out,'summary.json'),summary);disp(summary);
end
function c=curve(z,n,dmax)
fields=fieldnames(z.knots);f=fields{find(endsWith(fields,string(n)),1)};p=z.knots.(f);x=p.x_mm(:);y=p.P_kN(:);inside=x>0&x<dmax;xx=[0;x(inside);dmax];yy=interp1(x,y,xx,'linear');
c=struct('x',xx/dmax,'y',yy*(90*.2^(1/3))/100);assert(all(diff(c.y)>=-1e-12));
end
function cy=measure(n)
t=linspace(0,1,n);[u,v]=ndgrid(t,t);ok=u<v;cy=[u(ok),v(ok),ones(sum(ok,'all'),1)/sum(ok,'all')];
end
function h=sha(path)
fid=fopen(path,'rb');assert(fid>=0);cl=onCleanup(@()fclose(fid));b=fread(fid,inf,'*uint8');md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
