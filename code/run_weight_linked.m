function run_weight_linked(runId,mode,baseId,thresholdId,groupId)
if nargin<2,mode='full';end
if nargin<3,baseId='preload_analysis';end
if nargin<4,thresholdId='threshold_decisions';end
if nargin<5,groupId='source_groups';end
assert(any(strcmp(mode,{'full','smoke'})))
for nm={runId,baseId,thresholdId,groupId}
 assert(~isempty(regexp(nm{1},'^[a-zA-Z0-9_-]+$','once')))
end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);
assert(~isfolder(out) && ~isfile(out))
src=fullfile(root,'results',baseId);thr=fullfile(root,'results',thresholdId);
sig=study_signature(root);sf=jsondecode(fileread(fullfile(src,'signature.json')));
assert(strcmp(sig.sha256,sf.sha256))
Q=readtable(fullfile(thr,'threshold_comparison.csv'),'TextType','string');
Q=Q(Q.method=="sharp",:);assert(height(Q)==1092);
S=load_study_inputs(root);maps=S.curves;
t=readtable(fullfile(root,'data','derived_provenance','case_weight_alignment.csv'),'Encoding','UTF-8','TextType','string');
assert(height(t)==342 && numel(unique(t.data_hash))==342)
cy=raw(fullfile(root,'height_sensitivity','inputs','cycles115.bin'),4,'double');
assert(isequal(cy(:,1:2),S.cy(:,1:2)))
g=findgroups(t.DLC,t.yaw_deg,t.wind_speed_mps,t.record_duration_s);
assert(max(g)==62)
v=[t.weight_total t.weight_original t.weight_xlsx_original];vv=v./sum(v,1);
idx6=zeros(56,6);keep=[];n=0;
for ii=1:max(g)
 z=find(g==ii);
 if numel(z)==1,keep(end+1)=z;continue,end
 n=n+1;idx6(n,:)=z';
end
assert(n==56 && numel(keep)==6)
p=vv(:,1);b=vv(:,2);z=sort(b(idx6),2);
W=z.*sum(p(idx6),2)./sum(z,2);
assert(max(abs(W./z-1),[],'all')<1e-7)
datasets=struct;LABEL=struct;cap=[128,512,2048];
if strcmp(mode,'smoke'),cap=128;end
for b0={'geometry','decision'}
 L=assignment_hierarchy(S,b0{1},cap);
 for j=1:numel(cap)
  key=sprintf('%s_%d',b0{1},cap(j));a=load(fullfile(src,['archive_' key '.mat']),'G');
  LABEL.(key)=L{j};datasets.(key)=a.G;
 end
end
if strcmp(mode,'full')
 LABEL.original_14981=raw(fullfile(root,'results',groupId,'row_labels.bin'),1,'uint32');
 datasets.original_14981=S.originalG;
end
allrows={};ids=fieldnames(LABEL);
for j=1:numel(ids)
 key=ids{j};labels=LABEL.(key);G=datasets.(key);boxes=size(G,1);
 assert(isequal(unique(labels),(1:boxes)'))
 assert(all(cy(:,1)>=G(labels,1)&cy(:,1)<=G(labels,2)&cy(:,2)>=G(labels,3)&cy(:,2)<=G(labels,4)))
 H=sparse(cy(:,4),labels,cy(:,3),342,boxes);
 assert(max(abs((H'*p)./G(:,5)-1))<=1e-12)
 tasks=unique(Q.case_id(startsWith(Q.case_id,string(key)+"_")));
 if strcmp(mode,'smoke'),tasks=tasks(1:2);end
 for id=tasks(:)'
  e=load(fullfile(src,"case_"+id+".mat"),'lo','hi','rec','G');r=e.rec;assert(isequal(e.G,G))
  A=maps([maps.hotspot]==string(r.hotspot)&[maps.beta]==r.beta_A);
  B=maps([maps.hotspot]==string(r.hotspot)&[maps.beta]==r.beta_B);
  assert(isscalar(A) && isscalar(B))
  capA=fatigue_phi(response_range(A,G(:,1),G(:,4)));
  capB=fatigue_phi(response_range(B,G(:,1),G(:,4)));
  baseB=fatigue_phi(max(0,response_range(B,G(:,2),G(:,3))));
  [~,ca]=damage_values(A,S.cy);[~,cb]=damage_values(B,S.cy);
  X=accumarray(cy(:,4),cy(:,3).*ca,[342 1]);Y=accumarray(cy(:,4),cy(:,3).*cb,[342 1]);
  eta=64*eps*(boxes+100);pad0=eta*(capA+capB);
  for tau=[-.005 0 .005]
   pad=eta*(capA+(1+tau)*capB);scale=r.direct_A+(1+tau)*r.direct_B;
   if tau==0,f=e;
   else
    loc=sprintf('local_%s_threshold_%+d.mat',char(id),round(1e4*tau));
    f=load(fullfile(thr,loc),'lo','hi','Bf');
    assert(abs(f.Bf.factor-1-tau)<1e-14);
   end
   Z=H*[f.lo-pad,f.hi+pad,e.lo-pad0-max(tau*baseB,tau*capB),e.hi+pad0-min(tau*baseB,tau*capB),baseB];
   Z(:,6)=X-(1+tau)*Y;
   block=Z(keep,:)'*p(keep);
   val=zeros(1,6);
   for k=1:6
    field=Z(:,k);
    if ismember(k,[1 3 5]),a=sort(field(idx6),2,'descend');else,a=sort(field(idx6),2,'ascend');end
    val(k)=sum(a.*W,'all')+block(k);
   end
   T=Q(Q.case_id==id & abs(Q.threshold_pct-100*tau)<1e-10,:);
   d=T(T.construction=="direct_functional",:);b1=T(T.construction=="separate_combination",:);
   assert(height(d)==1&&height(b1)==1)
   answ=[vv'*Z;val];keys={'average','text','workbook','permutation'};
   assert(max(abs(answ(1,1:5)-[d.lower,d.upper,b1.lower,b1.upper,d.B_lower_from_archive]))<=1e-10*scale)
   assert(min(answ(:,5))>0)
   assert(max([answ(:,3)-answ(:,1);answ(:,2)-answ(:,4)])<=1e-10*scale)
   assert(max([answ(1:3,1)-answ(1:3,6);answ(1:3,6)-answ(1:3,2)])<=1e-10*scale)
   assert(max([answ(4,1)-answ(1,1),answ(1,2)-answ(4,2),answ(4,3)-answ(1,3),answ(1,4)-answ(4,4)])<=1e-10*scale)
   for m=1:4
    u=answ(m,:);ds=double(u(1)>0)-double(u(2)<0);bs=double(u(3)>0)-double(u(4)<0);
    assert(bs==0 || bs==ds)
    if m==1,assert(abs(ds)==d.resolved && abs(bs)==b1.resolved);end
    if m==4,assert(ds==0 || abs(ds)==d.resolved);end
    allrows{end+1}=struct('case_id',char(id),'hotspot',char(A.hotspot),'beta_A',A.beta,'beta_B',B.beta,'threshold_pct',100*tau,'assignment',keys{m},...
     'direct_lower',u(1),'direct_upper',u(2),'combined_lower',u(3),'combined_upper',u(4),'reference_lower',u(5),'scale',scale,...
     'direct_sign',ds,'combined_sign',bs,'minimum_normalized_endpoint',min(abs(u(1:4)))/scale);
   end
  end
 end
 fprintf('%s rows %d\n',key,numel(allrows))
end
R=struct2table([allrows{:}]);
if strcmp(mode,'smoke'),assert(height(R)==48);return,end
assert(height(R)==2184)
mkdir(out)
writetable(R,fullfile(out,'linked_thresholds.csv'));
for j=1:numel(ids)
 name=ids{j};fp=fopen(fullfile(out,[name '.bin']),'w','ieee-le');
 assert(fp>=0);nwrite=fwrite(fp,LABEL.(name),'uint32');fclose(fp);assert(nwrite==181009)
end
end
function x=raw(path,columns,kind)
fp=fopen(path,'r','ieee-le');assert(fp>=0)
c=onCleanup(@()fclose(fp));x=fread(fp,[columns,Inf],kind)';
end
