function R=future_response_timing(runId,sourceRunId)
if nargin<2,sourceRunId='response_updates';end
ext=fileparts(mfilename('fullpath'));root=fileparts(fileparts(ext));addpath(fullfile(root,'code'));
out=fullfile(ext,'results',runId);assert(~isfolder(out));mkdir(out);diary(fullfile(out,'diary.log'));cl=onCleanup(@()diary('off'));
source=fullfile(ext,'results',sourceRunId);z=load(fullfile(source,'response_suite.mat'));C=z.C;cfg=z.cfg;
assert(jsondecode(fileread(fullfile(source,'summary.json'))).passed);D=load_study_inputs(root);z=load(fullfile(source,'rebuilt_finite_rule.mat'));q=z.q;
ar=readtable(fullfile(source,'frozen_archives.csv'),'TextType','string');G=cell(height(ar),1);for a=1:height(ar),z=load(fullfile(source,ar.file(a)));G{a}=z.G;end
fitcurves=[D.curves,[C.A]];maxNumCompThreads(8);rng(cfg.seed,'twister');start=tic;
methods=["direct", "fixed_K2", "rebuilt_query", ar.builder'+"_"+string(ar.cells'), "rebuild_with_read"];
env=struct('started',char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyy-MM-dd''T''HH:mm:ssXXX')),'matlab',version,'release',version('-release'),'computer',computer,'threads',maxNumCompThreads,'source_run',sourceRunId,'repetitions',cfg.timing_repeats,'method_order','cyclic rotation after one complete warmup per method','resident_scope','All 20 response pairs and all60 thresholds; direct and quadratures reuse pair integrals for the three thresholds. Each archive computes60 query intervals.','rebuild_scope','Reread original input files + finite33column preparation + NNLS + source-node verification; no disk output inside timing.','quiet_campaign',true);
write_json(fullfile(out,'environment.json'),env);rows=struct([]);
for m=1:numel(methods),evaluate(m);end
for rep=1:cfg.timing_repeats
 order=circshift(1:numel(methods),[0,rep-1]);
 for m=order
  t=tic;[checksum,parts]=evaluate(m);elapsed=toc(t);
  r=struct('repetition',rep,'position',find(order==m),'method',methods(m),'seconds',elapsed,'checksum',checksum,'read_seconds',parts(1),'preparation_seconds',parts(2),'solve_seconds',parts(3));rows=future_append(rows,r);
  writetable(struct2table(rows),fullfile(out,'timing_repetitions.csv'));fprintf('repeat%d %s %.8gs\n',rep,methods(m),elapsed);
 end
end
T=struct2table(rows);summary=struct([]);
for m=1:numel(methods)
 x=T.seconds(T.method==methods(m));summary=future_append(summary,struct('method',methods(m),'median_seconds',median(x),'min_seconds',min(x),'max_seconds',max(x),'repetitions',numel(x)));
end
writetable(struct2table(summary),fullfile(out,'timing_summary.csv'));R=struct('passed',true,'elapsed_seconds',toc(start),'source_run',sourceRunId,'methods',summary,'shared_response_model_storage_excluded',true);write_json(fullfile(out,'summary.json'),R);
 function [sink,parts]=evaluate(m)
  sink=0;parts=[0 0 0];
  if m<=3
   if m==1,cy=D.cy;elseif m==2,cy=D.k2;else,cy=q;end
   for c=1:numel(C),da=damage_values(C(c).A,cy);db=damage_values(C(c).B,cy);sink=sink+sum(da-(1+cfg.thresholds_pct(:)/100)*db);end
  elseif m<=3+height(ar)
   g=G{m-3};for c=1:numel(C),for tau=cfg.thresholds_pct(:)'/100
    B=C(c).B;B.factor=1+tau;Q=interval_bounds(C(c).A,B,g);[lo,hi]=sharp_box_bounds(C(c).A,B,g);sink=sink+sum(g(:,5).*(lo+hi))+Q.padding;
   end,end
  else
   tr=tic;Dr=load_study_inputs(root);parts(1)=toc(tr);[qq,rr]=future_rebuild(Dr.cy,fitcurves,cfg);parts(2)=rr.preparation_seconds;parts(3)=rr.solve_seconds;sink=sum(qq(:,3));
  end
 end
end
