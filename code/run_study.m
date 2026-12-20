function run_study(mode,runId)
if nargin<1,mode='smoke';end
if nargin<2,runId=[mode '_' char(datetime('now','Format','yyyyMMdd_HHmmss'))];end
assert(any(strcmp(mode,{'modules','smoke','formal'})));assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')));
code=fileparts(mfilename('fullpath'));root=fileparts(code);addpath(code);
out=fullfile(root,'results',runId);
cfg=jsondecode(fileread(fullfile(root,'config','study.json')));rng(cfg.seed,'twister');
sig=study_signature(root);sp=fullfile(out,'signature.json');ep=fullfile(out,'environment.json');
if isfolder(out)
 if isfile(ep)
  previous=jsondecode(fileread(ep));
  assert(strcmp(previous.mode,mode),'study:modeMismatch','Existing runId belongs to a different mode.');
 end
 assert(~isfile(fullfile(out,'summary.json')),'study:completedRun','Completed outputs are immutable; choose a new runId.');
 if isfile(sp)
  old=jsondecode(fileread(sp));assert(strcmp(old.sha256,sig.sha256),'study:signatureMismatch','Signature differs; use a new runId.');
  assert(isfile(ep),'study:missingEnvironment','An existing signature without a mode record cannot be resumed safely.');
 else
  contents=dir(out);assert(all(ismember({contents.name},{'.','..'})),'study:untrackedOutput','Nonempty unsigned output cannot be reused.');
 end
else,mkdir(out);end
if ~isfile(sp),write_json(sp,sig);end
diary(fullfile(out,'diary.log'));clean=onCleanup(@()diary('off'));
env=struct('matlab',version,'release',version('-release'),'computer',computer,'license_base',license('test','MATLAB'),'optimization_available',license('test','Optimization_Toolbox'),'threads',maxNumCompThreads,'mode',mode,'seed',cfg.seed,'started',char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyy-MM-dd''T''HH:mm:ssXXX')),'signature',sig.sha256);
write_json(fullfile(out,'environment.json'),env);fprintf('MODE %s SIGNATURE %s\n',mode,sig.sha256);
D=load_study_inputs(root);test=coreModules(D);write_json(fullfile(out,'core_module_tests.json'),test);assert(test.passed);
if strcmp(mode,'modules'),write_json(fullfile(out,'summary.json'),struct('mode',mode,'passed',test.passed,'signature',sig.sha256,'completion',char(datetime('now','TimeZone','local'))));return;end
trainingCells={};n=0;
for h=1:numel(cfg.hotspots)
 B=findCurve(D,cfg.hotspots{h},1);
 for beta=cfg.training_preloads(:)'
  if beta==1,continue;end;n=n+1;trainingCells{n}=struct('A',findCurve(D,cfg.hotspots{h},beta),'B',B);
 end
end
training=[trainingCells{:}];
if strcmp(mode,'smoke'),budgets=16;queryPairs=[.5,1];builders={'geometry'};else,budgets=cfg.budgets(:)';queryPairs=nchoosek(cfg.preloads(:)',2);builders=cfg.builders;end
rows={};archiveRows={};ari=0;ri=0;
for bi=1:numel(builders)
 for nb=budgets
  method=builders{bi};key=sprintf('%s_%d',method,nb);ap=fullfile(out,['archive_' key '.mat']);
  if isfile(ap),z=load(ap,'G','details');G=z.G;details=z.details;
  else,[G,details]=build_archive(D.cy,nb,method,training);save(ap,'G','details','-v7');end
  dd=dir(ap);details.file_bytes=dd.bytes;details.archive_key=key;ari=ari+1;archiveRows{ari}=details;
  for h=1:numel(cfg.hotspots)
   for p=1:size(queryPairs,1)
    A=findCurve(D,cfg.hotspots{h},queryPairs(p,1));B=findCurve(D,cfg.hotspots{h},queryPairs(p,2));
    casekey=sprintf('%s_h%d_b%d_%d',key,h,round(A.beta*100),round(B.beta*100));
    rec=caseRun(A,B,G,D,casekey,out,cfg);ri=ri+1;rows{ri}=rec;
    fprintf('%d %s sharp/shared %.5g valid=%d time=%.3fs\n',ri,casekey,rec.sharp_width/rec.shared_width,rec.valid_all,rec.sharp_seconds);
   end
  end
 end
end
if strcmp(mode,'formal')
 for h=1:numel(cfg.hotspots)
  A=findCurve(D,cfg.hotspots{h},.5);B=findCurve(D,cfg.hotspots{h},1);key=sprintf('original_14981_h%d_b50_100',h);
  rec=caseRun(A,B,D.originalG,D,key,out,cfg);ri=ri+1;rows{ri}=rec;
 end
end
T=struct2table([rows{:}]);writetable(T,fullfile(out,'query_results.csv'));writetable(struct2table([archiveRows{:}]),fullfile(out,'archive_builds.csv'));
if strcmp(mode,'formal'),timing=runTiming(D,cfg);writetable(timing,fullfile(out,'timing_repetitions.csv'));end
summary=struct('mode',mode,'queries',height(T),'valid_all',all(T.valid_all),'maximum_containment_normalized_violation',max(T.violation_normalized),'mass_only_sharp_bounds',true,'machine_certified',false,'new_independent_physical_validation',false,'all_root_warning_boxes',sum(T.root_warning_boxes),'completion',char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyy-MM-dd''T''HH:mm:ssXXX')),'signature',sig.sha256);
write_json(fullfile(out,'summary.json'),summary);disp(summary);
end
function c=findCurve(D,h,b)
idx=find([D.curves.hotspot]==string(h)&abs([D.curves.beta]-b)<1e-12);assert(isscalar(idx));c=D.curves(idx);
end
function rec=caseRun(A,B,G,D,key,out,cfg)
cache=fullfile(out,['case_' key '.mat']);
if isfile(cache),z=load(cache,'rec');rec=z.rec;return;end
t=tic;Q=interval_bounds(A,B,G);ts=toc(t);
t=tic;[lo,hi,info]=sharp_box_bounds(A,B,G);te=toc(t);
t=tic;[da,fa]=damage_values(A,D.cy);[db,fb]=damage_values(B,D.cy);td=toc(t);dh=da-db;
t=tic;ka=damage_values(A,D.k2);kb=damage_values(B,D.k2);tk=toc(t);
pad=Q.padding;L=sum(G(:,5).*lo)-pad;U=sum(G(:,5).*hi)+pad;
low=[Q.lower,L];up=[Q.upper,U];scale=da+db;violation=max([low-dh,dh-up,0])/scale;
witness=gridWitness(A,B,G,lo,hi,cfg.local_grid,cfg.witness_tolerance);
rec=struct('case_id',string(key),'hotspot',A.hotspot,'beta_A',A.beta,'beta_B',B.beta,'boxes',size(G,1),'direct_A',da,'direct_B',db,'difference',dh,'change_pct',100*dh/db,'separate_lower',low(1),'separate_upper',up(1),'standard_lower',low(2),'standard_upper',up(2),'shared_lower',low(3),'shared_upper',up(3),'sharp_lower',L,'sharp_upper',U,'separate_width',(up(1)-low(1))/db,'standard_width',(up(2)-low(2))/db,'shared_width',(up(3)-low(3))/db,'sharp_width',(U-L)/db,'separate_resolved',low(1)>0||up(1)<0,'standard_resolved',low(2)>0||up(2)<0,'shared_resolved',low(3)>0||up(3)<0,'sharp_resolved',L>0||U<0,'interval_seconds',ts,'sharp_seconds',te,'direct_seconds',td,'k2_seconds',tk,'k2_difference',ka-kb,'k2_error_nominal',abs((ka-kb)-dh)/db,'violation_normalized',violation,'witness_violation',witness.max_normalized,'witness_passed',witness.passed,'root_warning_boxes',sum(info.rootWarnings>0),'valid_all',violation<=cfg.aggregate_tolerance&&witness.passed,'padding',pad);
save(cache,'rec','G','lo','hi','info','Q','witness','-v7');
end
function s=gridWitness(A,B,G,lo,hi,n,tol)
s=struct('count',0,'max_normalized',0,'passed',true);
for i=0:n-1
 for j=0:n-1
  u=gridCoordinate(G(:,1),G(:,2),i,n);v=gridCoordinate(G(:,3),G(:,4),j,n);m=u<=v;
  rA=response_range(A,u(m),v(m));rB=response_range(B,u(m),v(m));
  a=fatigue_phi(rA);b=fatigue_phi(rB);f=a-b;scale=max(a+b,realmin);
  e=max([lo(m)-f,f-hi(m),zeros(size(f))],[],2)./scale;
  s.max_normalized=max(s.max_normalized,max(e));s.count=s.count+numel(e);
 end
end
s.passed=s.max_normalized<=tol;
end
function x=gridCoordinate(lo,hi,i,n)
if i==0,x=lo;elseif i==n-1,x=hi;else,x=lo+(hi-lo)*i/(n-1);end
x=min(hi,max(lo,x));
assert(all(x>=lo & x<=hi));
end
function s=coreModules(D)
A=struct('x',[-2;0;2;4],'y',[-40;0;40;80]);B=A;G=[0 1 2 3 1 .5 2.5;1 1 2 2 2 1 2];
z=interval_bounds(A,B,G);assert(all(z.lower(2:3)==0) && all(z.upper(2:3)==0));
A.y=A.y*1.01;q=interval_bounds(A,B,G);rev=interval_bounds(B,A,G);
w=gridWitness(A,B,G,q.box_lower(:,3),q.box_upper(:,3),21,1e-10);
thin=[9,9.1,1;9.2,9.3,1;9.4,9.5,1;9.3,9.4,1];[g,dd]=build_archive(thin,3,'geometry',struct([]));
assert(all(g(:,6)<=g(:,7)) && dd.all_assigned);
err=max(abs([q.lower+rev.upper,q.upper+rev.lower]));
s=struct('passed',w.passed&&err<1e-18,'identity_exact',true,'reversal_residual',err,'thin_archive_geometry_passed',true,'cycle_rows',size(D.cy,1),'scope','Core vector interval and archive checks. Sharp solver checks use test_sharp_box_bounds.');
s.weighted_kernel=test_weighted_kernel();s.passed=s.passed && s.weighted_kernel.passed;
end
function T=runTiming(D,cfg)
rr={};k=0;
for h=1:numel(cfg.hotspots)
 A=findCurve(D,cfg.hotspots{h},.5);B=findCurve(D,cfg.hotspots{h},1);G=D.originalG;
 actions={@()interval_bounds(A,B,G),@()sharp_box_bounds(A,B,G),@()directDiff(A,B,D.cy),@()directDiff(A,B,D.k2)};
 for m=1:4,actions{m}();end
 for r=1:cfg.timing_repeats
  seq=circshift(1:4,[0,mod(r-1,4)]);
  for m=seq,t=tic;actions{m}();dt=toc(t);k=k+1;rr{k}=struct('hotspot',string(cfg.hotspots{h}),'repetition',r,'method',m,'seconds',dt);end
 end
end
T=struct2table([rr{:}]);
end
function d=directDiff(A,B,cy)
d=damage_values(A,cy)-damage_values(B,cy);
end
