function run_threshold_analysis(formalId,runId,analysisMode)
if nargin<1,formalId='preload_analysis';end;if nargin<2,runId='threshold_reproduction';end
if nargin<3,analysisMode='formal';end;assert(any(strcmp(analysisMode,{'smoke','formal'})));
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')) && ~isempty(regexp(formalId,'^[A-Za-z0-9_-]+$','once')));
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);assert(~isfolder(out));mkdir(out);
cfg=jsondecode(fileread(fullfile(root,'config/decision_protocol.json')));D=load_study_inputs(root);sig=study_signature(root);
src=fullfile(root,'results',formalId);old=jsondecode(fileread(fullfile(src,'signature.json')));assert(strcmp(sig.sha256,old.sha256),'Formal dependency signature changed.');
cases=dir(fullfile(src,'case_*.mat'));assert(numel(cases)==182,'Full declared formal scope is required.');
if strcmp(analysisMode,'smoke'),cases=cases(1:2);end
files={sig.dependencies.path};files=[files,{'code/run_threshold_analysis.m','code/analysis_signature.m','scripts/launch_extensions.py','config/decision_protocol.json',['results/' formalId '/signature.json'],['results/' formalId '/query_results.csv']}];
for j=1:numel(cases),files{end+1}=['results/' formalId '/' cases(j).name];end
write_json(fullfile(out,'signature.json'),analysis_signature(root,files));
write_json(fullfile(out,'run_request.json'),struct('analysis_mode',analysisMode,'source_formal',formalId,'case_count',numel(cases)));
diary(fullfile(out,'diary.log'));clean=onCleanup(@()diary('off'));
rr={};n=0;checks={};methods={'separate','standard','shared','sharp'};
for j=1:numel(cases)
 z=load(fullfile(src,cases(j).name),'rec','Q','G','lo','hi');r=z.rec;G=z.G;
 A=D.curves(find([D.curves.hotspot]==string(r.hotspot)&abs([D.curves.beta]-r.beta_A)<1e-12));
 B=D.curves(find([D.curves.hotspot]==string(r.hotspot)&abs([D.curves.beta]-r.beta_B)<1e-12));
 for t=cfg.thresholds_pct(:)'
  tau=t/100;Af=A;Bf=B;Af.factor=1;Bf.factor=1+tau;assert(Bf.factor>=0);
  Q=interval_bounds(Af,Bf,G);target=r.direct_A-Bf.factor*r.direct_B;scale=r.direct_A+Bf.factor*r.direct_B;
  tm=tic;
  if tau==0,lo=z.lo;hi=z.hi;reused=true;else,[lo,hi]=sharp_box_bounds(Af,Bf,G);reused=false;end
  sharpSeconds=toc(tm);L=sum(G(:,5).*lo)-Q.padding;U=sum(G(:,5).*hi)+Q.padding;
  directL=[Q.lower L];directU=[Q.upper U];
  dlo=min(tau*z.Q.B_lower,tau*z.Q.B_upper);dhi=max(tau*z.Q.B_lower,tau*z.Q.B_upper);
  oldL=zeros(1,4);oldU=oldL;
  for m=1:4,oldL(m)=r.([methods{m} '_lower'])-dhi;oldU(m)=r.([methods{m} '_upper'])-dlo;end
  local=localCheck(Af,Bf,G,lo,hi,cfg.local_grid);
  nesting=max([oldL(4)-L,U-oldU(4),0])/scale;
  for construction=1:2
   if construction==1,lower=oldL;upper=oldU;kind="separate_combination";else,lower=directL;upper=directU;kind="direct_functional";end
   for m=1:4
    resolved=lower(m)>0||upper(m)<0;n=n+1;
    rr{n}=struct('case_id',r.case_id,'hotspot',r.hotspot,'beta_A',r.beta_A,'beta_B',r.beta_B,'boxes',r.boxes,'threshold_pct',t,'method',string(methods{m}),'construction',kind,'lower',lower(m),'upper',upper(m),'width_over_DB',(upper(m)-lower(m))/r.direct_B,'direct_target',target,'resolved',resolved,'wrong_sign',(lower(m)>0&&target<=0)||(upper(m)<0&&target>=0),'normalized_violation',max([lower(m)-target,target-upper(m),0])/scale,'B_lower_from_archive',z.Q.B_lower,'relative_denominator_positive',z.Q.B_lower>0,'local_sharp_violation',local,'sharp_nesting_violation',nesting,'direct_sharp_seconds',sharpSeconds,'zero_threshold_reused_current_formal',reused);
   end
  end
  if tau~=0
   key=sprintf('local_%s_threshold_%+03d',char(r.case_id),round(t*100));
   save(fullfile(out,[key '.mat']),'lo','hi','Af','Bf','local','nesting','-v7');
  end
 end
 fprintf('THRESHOLD %d/%d %s\n',j,numel(cases),r.case_id);
end
T=struct2table([rr{:}]);writetable(T,fullfile(out,'threshold_comparison.csv'));
summary=struct('source_formal',formalId,'source_signature',sig.sha256,'rows',height(T),'case_threshold_pairs',height(T)/8,'wrong_sign_count',sum(T.wrong_sign),'max_containment_violation',max(T.normalized_violation),'max_local_violation',max(T.local_sharp_violation),'max_nesting_violation',max(T.sharp_nesting_violation),'all_positive_denominator',all(T.relative_denominator_positive),'all_passed',sum(T.wrong_sign)==0&&max(T.normalized_violation)<=cfg.containment_tolerance&&max(T.local_sharp_violation)<=cfg.local_tolerance&&max(T.sharp_nesting_violation)<=cfg.nesting_tolerance,'runtime',version,'completed',char(datetime('now','TimeZone','Asia/Shanghai')),'scope','Direct and combined bounds for a linear threshold contrast on labelled supports under a common loading measure in double precision.');
write_json(fullfile(out,'summary.json'),summary);disp(summary);assert(summary.all_passed);
end
function e=localCheck(A,B,G,lo,hi,n)
e=0;
for i=0:n-1
 for j=0:n-1
  u=coord(G(:,1),G(:,2),i,n);v=coord(G(:,3),G(:,4),j,n);m=u<=v;
  a=A.factor*fatigue_phi(response_range(A,u(m),v(m)));b=B.factor*fatigue_phi(response_range(B,u(m),v(m)));h=a-b;
  ev=max([lo(m)-h,h-hi(m),zeros(size(h))],[],2)./max(a+b,realmin);e=max(e,max(ev));
 end
end
end
function x=coord(lo,hi,i,n)
if i==0,x=lo;elseif i==n-1,x=hi;else,x=min(hi,max(lo,lo+(hi-lo)*i/(n-1)));end
end
