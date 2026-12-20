function R=run_future_response(runId,mode)
if nargin<2,mode='full';end
assert(any(strcmp(mode,{'modules','smoke','full'})));assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')));
ext=fileparts(mfilename('fullpath'));root=fileparts(fileparts(ext));addpath(fullfile(root,'code'),ext);
out=fullfile(ext,'results',runId);assert(~isfolder(out)&&~isfile(out),'future:immutable','Choose a fresh run identifier.');
cfg=jsondecode(fileread(fullfile(ext,'config.json')));assert(strcmp(version('-release'),'2024b'));assert(exist('lsqnonneg','file')==2);
mkdir(out);diary(fullfile(out,'diary.log'));clean=onCleanup(@()diary('off'));started=tic;maxNumCompThreads(8);rng(cfg.seed,'twister');
dep={'data/original_cycles.bin','data/original_cycles_shape.json','data/original_geometry.bin','data/original_geometry_shape.json','data/source_metadata.json','data/known_coefficients_rule.mat','code/load_study_inputs.m','code/build_archive.m','code/response_range.m','code/damage_values.m','code/fatigue_phi.m','code/sharp_box_bounds.m','code/interval_bounds.m'};
ef=dir(fullfile(ext,'*.m'));extras=[{'config.json','PROTOCOL.md'}, {ef.name}];records=struct('path',{},'sha256',{});
for j=1:numel(dep),records(end+1)=struct('path',string(dep{j}),'sha256',future_hash(fullfile(root,dep{j})));end
for j=1:numel(extras),records(end+1)=struct('path',string(['extensions/future_response/' extras{j}]),'sha256',future_hash(fullfile(ext,extras{j})));end
write_json(fullfile(out,'input_code_manifest.json'),records);copyfile(fullfile(ext,'config.json'),fullfile(out,'config_snapshot.json'));copyfile(fullfile(ext,'PROTOCOL.md'),fullfile(out,'protocol_snapshot.md'));
env=struct('started',char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyy-MM-dd''T''HH:mm:ssXXX')),'matlab',version,'release',version('-release'),'computer',computer,'threads',maxNumCompThreads,'optimization_license',license('test','Optimization_Toolbox'),'lsqnonneg_path',which('lsqnonneg'),'mode',mode,'seed',cfg.seed,'new_independent_physical_data',false,'timing_scope','Incidental execution times; controlled campaign is separate.');
write_json(fullfile(out,'environment.json'),env);
t=tic;D=load_study_inputs(root);readSeconds=toc(t);k2hash=future_hash(fullfile(root,'data','known_coefficients_rule.mat'));
tests=moduleTests(D,cfg);write_json(fullfile(out,'module_tests.json'),tests);assert(tests.passed);
if strcmp(mode,'modules'),R=struct('passed',true,'mode',mode,'elapsed_seconds',toc(started));write_json(fullfile(out,'summary.json'),R);return;end
training=struct('A',{},'B',{});for h=1:numel(cfg.hotspots)
 B=D.curves([D.curves.hotspot]==string(cfg.hotspots{h}) & [D.curves.beta]==1);
 for beta=cfg.training_preloads(:)',if beta==1,continue;end;A=D.curves([D.curves.hotspot]==B.hotspot & [D.curves.beta]==beta);training(end+1)=struct('A',A,'B',B);end
end
builders=cfg.builders;budgets=cfg.budgets(:)';if strcmp(mode,'smoke'),builders={'geometry'};budgets=128;end
archives={};ar=struct([]);na=0;
for bi=1:numel(builders),for nb=budgets
 na=na+1;[G,details]=build_archive(D.cy,nb,builders{bi},training);file=sprintf('frozen_%s_%d.mat',builders{bi},nb);save(fullfile(out,file),'G','details','-v7');archives{na}=G;
 ar=future_append(ar,struct('builder',string(builders{bi}),'cells',size(G,1),'file',string(file),'sha256',future_hash(fullfile(out,file)),'build_seconds',details.build_seconds,'mass_support_bytes',size(G,1)*40,'stored_array_bytes',numel(G)*8,'mass_relative_error',details.mass_relative_error,'membership_violation',details.maximum_membership_violation));
end,end
writetable(struct2table(ar),fullfile(out,'frozen_archives.csv'));write_json(fullfile(out,'freeze_record.json'),struct('frozen_at',char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyy-MM-dd''T''HH:mm:ssXXX')),'k2_sha256',k2hash,'new_response_values_seen_by_builders',false,'archives',ar));
C=future_cases(D,cfg);if strcmp(mode,'smoke'),C=C([1 2 3 11 12 13]);end
save(fullfile(out,'response_suite.mat'),'C','cfg','-v7');write_json(fullfile(out,'response_suite.json'),C);
meta=rmfield(C,{'A','B'});writetable(struct2table(meta),fullfile(out,'response_family_witnesses.csv'));
newcurves=[C.A];fitcurves=[D.curves,newcurves];
t=tic;Dreb=load_study_inputs(root);rebuildRead=toc(t);[q,rebuild,history]=future_rebuild(Dreb.cy,fitcurves,cfg);clear Dreb;
rebuild.read_seconds=rebuildRead;rebuild.end_to_end_seconds=rebuildRead+rebuild.build_seconds_excluding_read;
save(fullfile(out,'rebuilt_finite_rule.mat'),'q','rebuild','history','-v7');writematrix(q,fullfile(out,'rebuilt_finite_rule.csv'));writematrix(D.k2,fullfile(out,'fixed_K2.csv'));write_json(fullfile(out,'rebuild_summary.json'),rebuild);
pr=struct([]);qr=struct([]);nq=0;
for c=1:numel(C)
 A=C(c).A;B=C(c).B;t=tic;[da,fa]=damage_values(A,D.cy);[db,fb]=damage_values(B,D.cy);directSec=toc(t);
 t=tic;ka=damage_values(A,D.k2);kb=damage_values(B,D.k2);ksec=toc(t);
 t=tic;ra=damage_values(A,q);rb=damage_values(B,q);rsec=toc(t);
 pr=future_append(pr,struct('case_id',string(C(c).id),'hotspot',C(c).hotspot,'scenario',C(c).scenario,'is_control',C(c).is_control,'out_of_family',C(c).out_of_family,'direct_A',da,'direct_B',db,'direct_change_pct',100*(da-db)/db,'fixed_K2_A',ka,'fixed_K2_B',kb,'fixed_K2_change_pct',100*(ka-kb)/kb,'K2_contrast_error_pp',100*((ka-kb)-(da-db))/db,'K2_A_relative_error',(ka-da)/da,'rebuilt_A',ra,'rebuilt_B',rb,'rebuilt_change_pct',100*(ra-rb)/rb,'rebuilt_contrast_error_pp',100*((ra-rb)-(da-db))/db,'direct_pair_seconds',directSec,'K2_pair_seconds',ksec,'rebuilt_pair_seconds',rsec));
 for a=1:numel(archives)
  G=archives{a};for tau=cfg.thresholds_pct(:)'/100
   Bq=B;Bq.factor=1+tau;t=tic;Q=interval_bounds(A,Bq,G);[lo,hi,info]=sharp_box_bounds(A,Bq,G);elapsed=toc(t);
   L=G(:,5)'*lo-Q.padding;U=G(:,5)'*hi+Q.padding;truth=da-(1+tau)*db;kp=ka-(1+tau)*kb;rp=ra-(1+tau)*rb;
   violation=max([L-truth,truth-U,0])/(da+(1+tau)*db);resolved=L>0||U<0;signBound=double(L>0)-double(U<0);
   numericalZero=abs(truth)<=cfg.aggregate_tolerance*db;
   nw=witnessCheck(A,Bq,G,lo,hi,info);
   nq=nq+1;qr=future_append(qr,struct('case_id',string(C(c).id),'hotspot',C(c).hotspot,'scenario',C(c).scenario,'is_control',C(c).is_control,'out_of_family',C(c).out_of_family,'builder',ar(a).builder,'cells',ar(a).cells,'threshold_pct',100*tau,'direct_H',truth,'direct_H_over_DB',truth/db,'numerically_zero',numericalZero,'fixed_K2_H',kp,'rebuilt_H',rp,'K2_sign_mismatch',~numericalZero&&sign(kp)~=sign(truth),'rebuilt_sign_mismatch',~numericalZero&&sign(rp)~=sign(truth),'lower',L,'upper',U,'width_over_DB',(U-L)/db,'resolved',resolved,'resolved_sign_agrees',~resolved||numericalZero||signBound==sign(truth),'containment_violation_normalized',violation,'root_warning_boxes',info.rootWarningBoxCount,'witness_violation_normalized',nw,'sharp_and_padding_seconds',elapsed,'padding',Q.padding));
   save(fullfile(out,sprintf('bounds_%03d.mat',nq)),'lo','hi','info','L','U','-v7');
   fprintf('%03d %s %s %d tau=%+.4f H/DB=%+.6g width=%.6g resolved=%d time=%.3f\n',nq,C(c).id,ar(a).builder,ar(a).cells,tau,truth/db,(U-L)/db,resolved,elapsed);
  end
 end
 writetable(struct2table(pr),fullfile(out,'point_results.csv'));writetable(struct2table(qr),fullfile(out,'query_results.csv'));
end
T=struct2table(qr);P=struct2table(pr);new=~P.is_control;newQ=~T.is_control;
frozen=strcmp(k2hash,future_hash(fullfile(root,'data','known_coefficients_rule.mat')));for a=1:numel(ar),frozen=frozen&&strcmp(ar(a).sha256,future_hash(fullfile(out,ar(a).file)));end
passed=frozen&&all(T.containment_violation_normalized<=cfg.aggregate_tolerance)&&all(T.witness_violation_normalized<=cfg.aggregate_tolerance)&&all(T.resolved_sign_agrees)&&max(abs(P.direct_change_pct(P.is_control)))<=100*cfg.aggregate_tolerance;
R=struct('passed',passed,'mode',mode,'case_pairs',numel(C),'out_of_family_pairs',sum(new),'distinct_threshold_tasks',numel(C)*numel(cfg.thresholds_pct),'archive_query_rows',height(T),'freeze_hashes_unchanged',frozen,'raw_rows',size(D.cy,1),'raw_payload_bytes',numel(D.cy)*8,'fixed_K2_nodes',size(D.k2,1),'fixed_K2_payload_bytes',numel(D.k2)*8,'rebuilt_nodes',size(q,1),'max_new_K2_contrast_error_pp',max(abs(P.K2_contrast_error_pp(new))),'max_new_K2_damage_relative_error',max(abs(P.K2_A_relative_error(new))),'max_rebuilt_contrast_error_pp',max(abs(P.rebuilt_contrast_error_pp)),'K2_wrong_sign_records_including_archive_duplicates',sum(T.K2_sign_mismatch),'max_containment_violation_normalized',max(T.containment_violation_normalized),'max_witness_violation_normalized',max(T.witness_violation_normalized),'root_warning_boxes',sum(T.root_warning_boxes),'new_resolved_records',sum(T.resolved(newQ)),'new_archive_query_records',sum(newQ),'oracle_load_seconds',readSeconds,'elapsed_seconds',toc(started),'machine_certified',false,'new_independent_physical_data',false,'completed',char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyy-MM-dd''T''HH:mm:ssXXX')));
write_json(fullfile(out,'summary.json'),R);disp(R);assert(passed,'future:validation','Retain failed output and diagnose.');
end
function s=moduleTests(D,cfg)
X=struct('x',[0;1;2],'y',[0;1;3],'factor',1);Y=X;Y.y=Y.y+8;cy=[0 .5 1;.5 1.5 2;1 2 1];
exact=[.5;1.5;2];r=response_range(X,cy(:,1),cy(:,2));offset=response_range(Y,cy(:,1),cy(:,2));
[q,z]=future_rebuild(cy,[X,Y],cfg);err=abs(damage_values(X,q)-damage_values(X,cy))/damage_values(X,cy);
s=struct('original_rows',size(D.cy,1),'mass_positive',all(D.cy(:,3)>0),'analytic_range_error',max(abs(r-exact)),'offset_range_error',max(abs(r-offset)),'mini_rebuild_relative_error',err,'mini_positive',z.positive_weights,'passed',isequal(r,exact)&&isequal(r,offset)&&err<1e-10&&z.positive_weights);
end
function v=witnessCheck(A,B,G,lo,hi,info)
v=0;
for kind=1:2
 if kind==1,uv=info.argmin;else,uv=info.argmax;end
 ra=response_range(A,uv(:,1),uv(:,2));rb=response_range(B,uv(:,1),uv(:,2));fa=fatigue_phi(ra)*A.factor;fb=fatigue_phi(rb)*B.factor;h=fa-fb;
 e=max([lo-h,h-hi,zeros(size(h))],[],2)./max(fa+fb,realmin);v=max(v,max(e));
end
end
