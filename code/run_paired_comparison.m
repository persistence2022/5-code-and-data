function run_paired_comparison(runId,formalId,externalId,jointId)
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<2,formalId='preload_analysis';end
if nargin<3,externalId='external_transfer';end
if nargin<4,jointId='ideal_joint';end
assert(nargin>=1 && ~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')),'Use a fresh simple run ID.');
for s={formalId,externalId,jointId},assert(~isempty(regexp(s{1},'^[A-Za-z0-9_-]+$','once')));end
addpath(fullfile(root,'code'));addpath(fullfile(root,'code','comparison'));maxNumCompThreads(8);
D=load_study_inputs(root);out=fullfile(root,'results',runId);assert(~isfolder(out));mkdir(out);
rows={};n=0;files=dir(fullfile(root,'results',formalId,'case_*.mat'));
for i=1:numel(files)
 z=load(fullfile(files(i).folder,files(i).name));r=z.rec;
 A=D.curves([D.curves.hotspot]==string(r.hotspot)&abs([D.curves.beta]-r.beta_A)<1e-12);B=D.curves([D.curves.hotspot]==string(r.hotspot)&abs([D.curves.beta]-r.beta_B)<1e-12);
 n=n+1;rows{n}=compare(A,B,z.G,z.lo,z.hi,files(i).name);
end
files=dir(fullfile(root,'results',externalId,'case_*.mat'));
for i=1:numel(files),z=load(fullfile(files(i).folder,files(i).name));n=n+1;rows{n}=compare(z.A,z.B,z.G,z.lo,z.hi,files(i).name);end
zj=load(fullfile(root,'results',jointId,'analytic_inputs.mat'));
files=[dir(fullfile(root,'results',jointId,'case_*.mat'));dir(fullfile(root,'results',jointId,'control_*.mat'))];
for i=1:numel(files)
 z=load(fullfile(files(i).folder,files(i).name));pa=z.rec.preload_A_kN;pb=z.rec.preload_B_kN;
 A=zj.curves(zj.cfg.preloads_kN==pa);B=zj.curves(zj.cfg.preloads_kN==pb);
 if isfield(z,'lowG'),G=z.lowG;else,G=z.G;end
 n=n+1;rows{n}=compare(A,B,G,z.lo,z.hi,files(i).name);
end
writetable(struct2table([rows{:}]),fullfile(out,'equivalence.csv'));
T=struct2table([rows{:}]);assert(all(T.passed));
names={'reference_full_degree','optimized_reduced_degree','direct_pair','interval_bundle','K2_pair'};rr={};k=0;
for h=["TC1-18","TC2-18"]
 A=D.curves([D.curves.hotspot]==h & [D.curves.beta]==.5);B=D.curves([D.curves.hotspot]==h & [D.curves.beta]==1);G=D.originalG;
 for m=1:5,execute(m,A,B,G,D);end
 for rep=1:7
  order=mod((0:4)+rep-1,5)+1;
  for slot=1:5,m=order(slot);t=tic;execute(m,A,B,G,D);dt=toc(t);k=k+1;
   rr{k}=struct('hotspot',h,'repetition',rep,'slot',slot,'method',string(names{m}),'seconds',dt);
  end
 end
end
T=struct2table([rr{:}]);writetable(T,fullfile(out,'timing_repetitions.csv'));ss={};k=0;
for h=["TC1-18","TC2-18"]
 for m=string(names),v=T.seconds(T.hotspot==h&T.method==m);k=k+1;ss{k}=struct('hotspot',h,'method',m,'median_seconds',median(v),'min_seconds',min(v),'max_seconds',max(v),'repetitions',numel(v));end
end
writetable(struct2table([ss{:}]),fullfile(out,'summary.csv'));
write_json(fullfile(out,'environment.json'),struct('matlab',version,'threads',maxNumCompThreads,'repeats',7,'rotating_order',true,'warmup_each_method',true,'external_process_isolation','User controls concurrent workloads; see invocation record','core_signature',study_signature(root),'scope','Both full and reduced engines use identical stable weighted-kernel evaluation; outputs checked before timing. Five methods, shared resident inputs, seven repeats.'));
end
function rec=compare(A,B,G,lo,hi,key)
 if ~isfield(A,'factor'),A.factor=1;end
 if ~isfield(B,'factor'),B.factor=1;end
 [L,U,info]=sharp_box_bounds_full_degree(A,B,G);q=interval_bounds(A,B,G);
 ar=max(0,response_range(A,G(:,1),G(:,4)));br=max(0,response_range(B,G(:,1),G(:,4)));
 scale=max(A.factor*fatigue_phi(ar)+B.factor*fatigue_phi(br),realmin);
 er=max(max(abs([L-lo,U-hi]),[],2)./scale);
 feasible=all(info.argmin(:,1)>=G(:,1)&info.argmin(:,1)<=G(:,2)&info.argmin(:,2)>=G(:,3)&info.argmin(:,2)<=G(:,4)&info.argmin(:,1)<=info.argmin(:,2))&&all(info.argmax(:,1)>=G(:,1)&info.argmax(:,1)<=G(:,2)&info.argmax(:,2)>=G(:,3)&info.argmax(:,2)<=G(:,4)&info.argmax(:,1)<=info.argmax(:,2));
 rec=struct('case_id',key,'boxes',size(G,1),'max_normalized_bound_difference',er,'feasible_witnesses',feasible,'passed',er<=1e-10&&feasible);
end
function execute(m,A,B,G,D)
 switch m
 case 1,sharp_box_bounds_full_degree(A,B,G);
 case 2,sharp_box_bounds(A,B,G);
 case 3,damage_values(A,D.cy);damage_values(B,D.cy);
 case 4,interval_bounds(A,B,G);
 case 5,damage_values(A,D.k2);damage_values(B,D.k2);
 end
end
