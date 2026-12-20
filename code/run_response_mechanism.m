function run_response_mechanism(runId,analysisMode)
if nargin<1,runId='mechanism001';end
if nargin<2,analysisMode='formal';end;assert(any(strcmp(analysisMode,{'smoke','formal'})));
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')));
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);assert(~isfolder(out));mkdir(out);
sig=study_signature(root);files={sig.dependencies.path};files=[files,{'code/run_response_mechanism.m','code/analysis_signature.m','scripts/launch_extensions.py','config/decision_protocol.json'}];
write_json(fullfile(out,'signature.json'),analysis_signature(root,files));
write_json(fullfile(out,'run_request.json'),struct('analysis_mode',analysisMode));
diary(fullfile(out,'diary.log'));clean=onCleanup(@()diary('off'));
cfg=jsondecode(fileread(fullfile(root,'config/decision_protocol.json')));D=load_study_inputs(root);
rk=90*.2^(1/3);a=rk*[0;0;.5;.5;2];b=rk*[1;2;1;.5;2];expected=1e-7/rk*[1;4;1.9375;.3125;12];actual=stableSecant(a,b);
unit=struct('analytic_cases',5,'max_relative_error',max(abs(actual-expected)./expected));unit.passed=unit.max_relative_error<=cfg.local_tolerance;write_json(fullfile(out,'secant_module_test.json'),unit);assert(unit.passed);
sr={};ir={};cr={};n=0;ni=0;nc=0;
count=numel(D.curves);if strcmp(analysisMode,'smoke'),count=2;end
for k=1:count
 A=D.curves(k);B=D.curves(find([D.curves.hotspot]==A.hotspot & [D.curves.beta]==1));
 assert(A.factor==1 && B.factor==1 && A.x(1)==B.x(1) && A.x(end)==B.x(end),'Attribution requires unit factors and a common response domain.');
 rA=response_range(A,D.cy(:,1),D.cy(:,2));rB=response_range(B,D.cy(:,1),D.cy(:,2));
 [da,fa]=damage_values(A,D.cy);[db,fb]=damage_values(B,D.cy);
 kap=stableSecant(rA,rB);assert(all(kap>=0));
 direct=da-db;weighted=D.cy(:,3).*kap;
 x=unique([A.x;B.x]);ya=interp1(A.x,A.y,x);yb=interp1(B.x,B.y,x);
 sa=diff(ya)./diff(x);sb=diff(yb)./diff(x);deltaSlope=sa-sb;
 contributions=zeros(numel(x)-1,1);integratedDifference=zeros(size(rA));
 for j=1:numel(x)-1
  ell=max(0,min(D.cy(:,2),x(j+1))-max(D.cy(:,1),x(j)));
  K=sum(weighted.*ell);contributions(j)=deltaSlope(j)*K;
  integratedDifference=integratedDifference+deltaSlope(j)*ell;
  ni=ni+1;ir{ni}=struct('hotspot',A.hotspot,'beta_A',A.beta,'beta_B',1,'interval',j,'load_lo_kNm',x(j),'load_hi_kNm',x(j+1),'slope_A_MPa_per_kNm',sa(j),'slope_B_MPa_per_kNm',sb(j),'slope_difference_MPa_per_kNm',deltaSlope(j),'sensitivity_K_kNm_per_MPa',K,'damage_contribution',contributions(j),'contribution_pct_DB',100*contributions(j)/db,'cumulative_change_pct',100*sum(contributions(1:j))/db);
 end
 for j=1:numel(x)
  nc=nc+1;cr{nc}=struct('hotspot',A.hotspot,'beta_A',A.beta,'load_kNm',x(j),'oriented_A_MPa',ya(j),'oriented_B_MPa',yb(j),'difference_MPa',ya(j)-yb(j),'centred_difference_MPa',ya(j)-yb(j)-(interp1(x,ya,0)-interp1(x,yb,0)));
 end
 recon=sum(contributions);err=abs(recon-direct)/(da+db);
 rangeResidual=max(abs(integratedDifference-(rA-rB))./max(rA+rB,realmin));
 rowRecon=sum(D.cy(:,3).*kap.*(rA-rB));secantError=abs(rowRecon-direct)/(da+db);
 positive=sum(max((fa-fb).*D.cy(:,3),0));negative=sum(min((fa-fb).*D.cy(:,3),0));
 offset=A;offset.y=offset.y+128;doffset=damage_values(offset,D.cy);offsetError=abs(doffset-da)/da;
 n=n+1;sr{n}=struct('hotspot',A.hotspot,'beta_A',A.beta,'beta_B',1,'damage_A',da,'damage_B',db,'direct_difference',direct,'change_pct',100*direct/db,'slope_attribution',recon,'reconstruction_normalized_error',err,'secant_normalized_error',secantError,'range_identity_max_normalized_error',rangeResidual,'offset_128MPa_relative_error',offsetError,'all_domain_weak_increase',all(deltaSlope>=0),'all_domain_weak_decrease',all(deltaSlope<=0),'positive_slope_intervals',sum(deltaSlope>0),'negative_slope_intervals',sum(deltaSlope<0),'positive_cycle_contribution',positive,'negative_cycle_contribution',negative,'positive_interval_contribution',sum(max(contributions,0)),'negative_interval_contribution',sum(min(contributions,0)),'passed',max([err secantError offsetError rangeResidual])<=cfg.containment_tolerance);
end
T=struct2table([sr{:}]);writetable(T,fullfile(out,'mechanism_summary.csv'));writetable(struct2table([ir{:}]),fullfile(out,'interval_attribution.csv'));writetable(struct2table([cr{:}]),fullfile(out,'response_differences.csv'));
write_json(fullfile(out,'summary.json'),struct('comparisons',height(T),'interval_rows',ni,'all_passed',all(T.passed),'max_reconstruction_error',max(T.reconstruction_normalized_error),'max_secant_error',max(T.secant_normalized_error),'max_offset_error',max(T.offset_128MPa_relative_error),'runtime',version,'completed',char(datetime('now','TimeZone','Asia/Shanghai')),'scope','Exact allocation of the damage difference to moment intervals under fixed piecewise-linear responses and a range-based fatigue law.'));
assert(all(T.passed));
end
function k=stableSecant(a,b)
rk=90*.2^(1/3);x=a/rk;y=b/rk;lo=min(x,y);hi=max(x,y);k=zeros(size(x));
same=(hi<1)|(lo>=1);p=5*ones(size(x));p(lo>=1)=3;
for exponent=[3 5]
 m=same & p==exponent;s=zeros(nnz(m),1);
 for j=0:exponent-1,s=s+x(m).^(exponent-1-j).*y(m).^j;end
 k(m)=1e-7/rk*s;
end
m=~same;s5=zeros(nnz(m),1);s3=s5;
for j=0:4,s5=s5+lo(m).^j;end
for j=0:2,s3=s3+hi(m).^j;end
k(m)=1e-7/rk*((hi(m)-1).*s3+(1-lo(m)).*s5)./(hi(m)-lo(m));
end
