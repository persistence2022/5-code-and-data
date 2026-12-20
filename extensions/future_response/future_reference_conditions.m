function R=future_reference_conditions(runId,sourceRunId)
if nargin<2,sourceRunId='response_updates';end
ext=fileparts(mfilename('fullpath'));root=fileparts(fileparts(ext));addpath(fullfile(root,'code'));
out=fullfile(ext,'results',runId);assert(~isfolder(out));mkdir(out);source=fullfile(ext,'results',sourceRunId);
ar=readtable(fullfile(source,'frozen_archives.csv'),'TextType','string');D=load_study_inputs(root);rows=struct([]);
for j=1:height(ar)
 p=fullfile(source,ar.file(j));assert(strcmp(future_hash(p),ar.sha256(j)));z=load(p);G=z.G;
 for h=["TC1-18","TC2-18"]
  B=D.curves([D.curves.hotspot]==h & [D.curves.beta]==1);lr=max(0,response_range(B,G(:,2),G(:,3)));ur=response_range(B,G(:,1),G(:,4));
  L=sum(G(:,5).*fatigue_phi(lr));U=sum(G(:,5).*fatigue_phi(ur));pad=64*eps*(size(G,1)+100)*U;
  rows=future_append(rows,struct('builder',ar.builder(j),'cells',ar.cells(j),'hotspot',h,'reference_beta',1,'lower_unpadded',L,'lower_with_numeric_allowance',L-pad,'upper_unpadded',U,'padding',pad,'strict_positive_reference',L-pad>0,'archive_sha256',ar.sha256(j)));
 end
end
T=struct2table(rows);writetable(T,fullfile(out,'reference_damage_bounds.csv'));R=struct('passed',all(T.strict_positive_reference),'frozen_archives',height(ar),'reference_cases',height(T),'minimum_reference_lower',min(T.lower_with_numeric_allowance),'source_run',sourceRunId,'criterion','LB = sum mass*Phi(max(0,s(vlo)-s(uhi))) minus disclosed double allowance >0','machine_certified',false);write_json(fullfile(out,'summary.json'),R);disp(R);assert(R.passed);
end
