function run_scale_robustness(runId)
if nargin<1,runId='scale_reproduction';end
here=fileparts(mfilename('fullpath'));pkg=fileparts(fileparts(here));
addpath(fullfile(pkg,'code'));
out=fullfile(here,'results',runId);assert(~isfolder(out),'Use a fresh runId.');mkdir(out);
cfg=jsondecode(fileread(fullfile(here,'protocol.json')));
write_json(fullfile(out,'protocol.json'),cfg);
meta=struct('version',version,'release',version('-release'),'computer',computer,...
 'started',char(datetime('now','TimeZone','UTC')),'entry',mfilename,...
 'purpose','Deterministic sensitivity; not measured uncertainty');
write_json(fullfile(out,'environment.json'),meta);
diary(fullfile(out,'run.log'));cl=onCleanup(@()diary('off'));
f=makeFast([1;2;3],[1;2;4]);a=.83;
fixtureError=abs(fastDamage(f,a)-a^5*fastDamage(f,1))/max(fastDamage(f,1),realmin);
assert(fixtureError<1e-12);
D=load_study_inputs(pkg);C=D.curves;F=cell(1,numel(C));baseline=zeros(numel(C),1);
for k=1:numel(C)
 r=response_range(C(k),D.cy(:,1),D.cy(:,2));
 F{k}=makeFast(r,D.cy(:,3));baseline(k)=damage_values(C(k),D.cy);
 assert(abs(fastDamage(F{k},1)-baseline(k))/max(baseline(k),realmin)<cfg.verification_normalized_tolerance);
end
rows={};grid={};nr=0;ng=0;
for ia=1:numel(C)
 for ib=1:numel(C)
  if C(ia).hotspot~=C(ib).hotspot || C(ia).beta>=C(ib).beta,continue,end
  nr=nr+1;delta=baseline(ia)-baseline(ib);sg=sign(delta);assert(sg~=0);
  lo=0;hi=cfg.margin_search_max;crossed=boundary(hi)<=0;
  if crossed
   while hi-lo>cfg.epsilon_bisection_width
    mid=(lo+hi)/2;if boundary(mid)>0,lo=mid;else,hi=mid;end
   end
  else,lo=hi;hi=NaN;end
  rows{nr}=struct('pair_id',nr,'hotspot',char(C(ia).hotspot),'A_index',ia,'B_index',ib,...
   'beta_A',C(ia).beta,'beta_B',C(ib).beta,'D_A',baseline(ia),'D_B',baseline(ib),...
   'relative_change_pct',100*delta/baseline(ib),'sign',sg,...
   'epsilon_lower',lo,'epsilon_upper',hi,'crossing_found',crossed,...
   'lower_margin_pct',100*lo,'upper_margin_pct',100*hi);
  for e=reshape(cfg.epsilon_grid,1,[])
   ng=ng+1;
   l=fastDamage(F{ia},1-e)-fastDamage(F{ib},1+e);
   u=fastDamage(F{ia},1+e)-fastDamage(F{ib},1-e);
   grid{ng}=struct('pair_id',nr,'epsilon',e,'epsilon_pct',100*e,'lower',l,'upper',u,...
    'lower_over_nominal_DB',l/baseline(ib),'upper_over_nominal_DB',u/baseline(ib),...
    'resolved',l>0||u<0,'reference_sign',sg);
  end
 end
end
rows=[rows{:}];grid=[grid{:}];
assert(nr==30);writetable(struct2table(rows),fullfile(out,'scale_margins.csv'));
writetable(struct2table(grid),fullfile(out,'scale_grid.csv'));
summary=struct('pairs',nr,'grid_rows',ng,'analytic_fixture_error',fixtureError,...
 'maximum_epsilon_bracket_width',max([rows.epsilon_upper]-[rows.epsilon_lower]),...
 'minimum_margin_pct',min([rows.upper_margin_pct]),'maximum_margin_pct',max([rows.upper_margin_pct]),...
 'complete',true,'scope',cfg.scope);
write_json(fullfile(out,'summary.json'),summary);disp(summary);
 function y=boundary(e)
  if sg>0,y=fastDamage(F{ia},1-e)-fastDamage(F{ib},1+e);
  else,y=fastDamage(F{ib},1-e)-fastDamage(F{ia},1+e);end
 end
end
function f=makeFast(r,w)
[r,ix]=sort(r);w=w(ix);rk=90*.2^(1/3);
p5=w.*(r/rk).^5/1e7;p3=w.*(r/90).^3/2e6;
f=struct('r',r,'p5',[0;cumsum(p5)],'p3',[0;cumsum(p3)],'rk',rk);
end
function d=fastDamage(f,a)
assert(a>0);lo=0;hi=numel(f.r);cut=f.rk/a;
while lo<hi
 mid=ceil((lo+hi)/2);
 if f.r(mid)<cut,lo=mid;else,hi=mid-1;end
end
d=a^5*f.p5(lo+1)+a^3*(f.p3(end)-f.p3(lo+1));
end
