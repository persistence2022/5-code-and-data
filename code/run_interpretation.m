function run_interpretation(formalId,runId)
if nargin<1,formalId='preload_analysis';end;if nargin<2,runId='attribution_reproduction';end
assert(~isempty(regexp(formalId,'^[A-Za-z0-9_-]+$','once')) && ~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')));
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);assert(~isfolder(out));mkdir(out);
sig=study_signature(root);old=jsondecode(fileread(fullfile(root,'results',formalId,'signature.json')));assert(strcmp(sig.sha256,old.sha256),'Referenced core signature changed.');
write_json(fullfile(out,'signature.json'),study_signature(root,{'code/run_interpretation.m',['results/' formalId '/signature.json'],['results/' formalId '/query_results.csv']}));
D=load_study_inputs(root);cfg=jsondecode(fileread(fullfile(root,'config','study.json')));rows={};n=0;
for h=1:numel(cfg.hotspots)
 id=find([D.curves.hotspot]==string(cfg.hotspots{h}) & [D.curves.beta]==1);B=D.curves(id);[db,b]=damage_values(B,D.cy);
 for bb=cfg.preloads(:)'
  id=find([D.curves.hotspot]==B.hotspot & [D.curves.beta]==bb);A=D.curves(id);[da,a]=damage_values(A,D.cy);delta=(a-b).*D.cy(:,3);r=response_range(A,D.cy(:,1),D.cy(:,2));
  n=n+1;rows{n}=struct('hotspot',A.hotspot,'beta',bb,'damage',da,'reference_damage',db,'change_pct',100*(da-db)/db,'positive_contribution',sum(max(delta,0)),'negative_contribution',sum(min(delta,0)),'weighted_mass_positive_change',sum(D.cy(delta>0,3)),'weighted_mass_negative_change',sum(D.cy(delta<0,3)),'damage_from_ranges_above_knee',sum(a(r>=90*.2^(1/3)).*D.cy(r>=90*.2^(1/3),3)),'max_range_MPa',max(r));
 end
end
writetable(struct2table([rows{:}]),fullfile(out,'response_diagnostics.csv'));
files=dir(fullfile(root,'results',formalId,'case_*.mat'));rr={};n=0;methods={'separate','standard','shared','sharp'};
for k=1:numel(files)
 z=load(fullfile(files(k).folder,files(k).name),'rec','Q');q=z.Q;r=z.rec;
 for t=cfg.thresholds_pct(:)'
  tau=t/100;dlo=min(tau*q.B_lower,tau*q.B_upper);dhi=max(tau*q.B_lower,tau*q.B_upper);target=r.difference-tau*r.direct_B;
  for m=1:4
   lo=r.([methods{m} '_lower'])-dhi;hi=r.([methods{m} '_upper'])-dlo;resolved=lo>0||hi<0;
   n=n+1;rr{n}=struct('case_id',r.case_id,'method',string(methods{m}),'threshold_pct',t,'lower_delta_minus_threshold_DB',lo,'upper_delta_minus_threshold_DB',hi,'direct_target',target,'resolved',resolved,'wrong_sign',(lo>0 && target<=0)||(hi<0 && target>=0),'normalized_violation',max([lo-target,target-hi,0])/(r.direct_A+r.direct_B));
  end
 end
end
T=struct2table([rr{:}]);writetable(T,fullfile(out,'threshold_decisions.csv'));
write_json(fullfile(out,'summary.json'),struct('source_formal',formalId,'source_signature',jsondecode(fileread(fullfile(root,'results',formalId,'signature.json'))).sha256,'threshold_rows',height(T),'wrong_sign_count',sum(T.wrong_sign),'max_violation',max(T.normalized_violation),'completed',char(datetime('now','TimeZone','Asia/Shanghai')),'scope','Separate bounds on the paired difference and the reference damage. Cycle contributions use the full loading measure.'));
end
