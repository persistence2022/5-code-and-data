function run_source_groups(runId,mode)
if nargin<2,mode='full';end
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')) && any(strcmp(mode,{'full','smoke'})))
root=fileparts(fileparts(mfilename('fullpath')));dest=fullfile(root,'results',runId);
assert(~isfolder(dest) && ~isfile(dest))
m=jsondecode(fileread(fullfile(root,'data','source_metadata.json')));
S=load_study_inputs(root);cy=S.cy;C=m.curves(m.my);
assert(numel(C)==6 && all(strcmp({C.family},'MY')))
for j=1:6
 r=C(j);x=r.x(:);y=r.y(:)*sign(r.y(end)-r.y(1))*r.stressFactor;
 assert(all(diff(x)>0) && all(diff(y)>=0) && min(cy(:,1))>=x(1) && max(cy(:,2))<=x(end))
 f{j}=griddedInterpolant(x,y,'linear','none');
end
if strcmp(mode,'smoke')
 p=cy(1:200:end,:);[a,~,labels,pop]=partition(p,f,2000,16,.15);
 assert(sum(pop)==size(p,1) && all(labels>0) && size(a,1)>1)
 fprintf('Small grouped measure %d rows, %d leaves.\n',size(p,1),size(a,1))
 return
end
order=m.options.tolerances(:);assert(all(diff(order)<0) && order(end)==.01)
[G,T,labels,pop]=partition(cy,f,m.options.maxLeaves,m.options.batchSize,order);
assert(isequal(pop(:),double(m.rowsPerLeaf(:))) && isequal(size(S.originalG),size(G)))
assert(isequal(G(:,1:4),S.originalG(:,1:4)))
assert(max(abs(G(:,5)./S.originalG(:,5)-1))<=64*eps)
delta=abs(G(:,6:7)-S.originalG(:,6:7));assert(max(delta./max(1,max(abs(G(:,1:4)),[],2)),[],'all')<=64*eps)
assert(abs(sum(G(:,5))/sum(cy(:,3))-1)<1e-12)
fprintf('Exact geometry %d. All %d rows assigned.\n',isequal(G,S.originalG),numel(labels))
GM=G;GM(:,6)=mean(G(:,1:2),2);GM(:,7)=mean(G(:,3:4),2);
ids=GM(:,6)>GM(:,7);
point=min(max(mean(GM(ids,6:7),2),max(GM(ids,[1 3]),[],2)),min(GM(ids,[2 4]),[],2));
GM(ids,6:7)=[point point];
assert(all(GM(:,6)<=GM(:,7)))
M={G,GM};R={};methods={'separate','standard','shared','sharp'};variants={'weighted','geometric'};
for i=[1 7]
 B=S.curves(i);A=S.curves(i+5);
 assert(A.beta==.5 && B.beta==1 && A.hotspot==B.hotspot)
 da=damage_values(A,cy);db=damage_values(B,cy);
 for tau=[0 -.005 .005]
  B.factor=1+tau;target=da-(1+tau)*db;scale=da+(1+tau)*db;
  for v=1:2
   X=M{v};
   q=interval_bounds(A,B,X);
   [lo,up]=sharp_box_bounds(A,B,X);l=[q.lower sum(X(:,5).*lo)-q.padding];u=[q.upper sum(X(:,5).*up)+q.padding];
   assert(all(l<=target+scale*1e-10 & u>=target-scale*1e-10))
   if v==1,L1=l;U1=u;else,assert(max(abs([l([1 4])-L1([1 4]) u([1 4])-U1([1 4])]))<=1e-10*scale);end
   assert(q.B_lower>0)
   for j=1:4
    R{end+1}=struct('hotspot',char(A.hotspot),'threshold_pct',100*tau,'representative',variants{v},'method',methods{j},...
     'direct_target',target,'lower',l(j),'upper',u(j),'strict_sign',double(l(j)>0)-double(u(j)<0),'width_over_nominal',(u(j)-l(j))/db);
   end
  end
 end
end
mkdir(dest);writetable(T,fullfile(dest,'group_sequence.csv'));
writetable(struct2table([R{:}]),fullfile(dest,'representative_sensitivity.csv'))
write_matrix(fullfile(dest,'groups.bin'),G,'double')
write_matrix(fullfile(dest,'row_labels.bin'),labels,'uint32')
disp(T)
end
function write_matrix(f,a,kind)
fid=fopen(f,'w','ieee-le');assert(fid>=0)
clean=onCleanup(@()fclose(fid));n=fwrite(fid,a',kind);assert(n==numel(a))
end
function [G,T,labels,pop]=partition(cy,f,limit,batch,tols)
N=size(cy,1);M=2*limit+10;
assert(all(cy(:,3)>0) && all(cy(:,1)<=cy(:,2)))
pool=cell(M,1);active=false(M,1);eligible=false(M,1);H=zeros(M,7);pop=zeros(M,1);
lo=zeros(M,numel(f));hi=lo;
pool{1}=uint32((1:N)');at=1;stats(1)
guard=min(1e-4,32*eps*(N+100));stops=zeros(numel(tols),1);max_gap=stops;
for j=1:numel(tols)
 while true
  ids=find(active);
  u=sum(hi(ids,:),1)*(1+guard);l=sum(lo(ids,:),1)*(1-guard);
  gap=(u-l)./l;gap(u==0)=0;
  if max(gap)<=tols(j),break,end
  cand=find(active&eligible);
  assert(~isempty(cand) && numel(ids)<limit)
  u(u==0)=1;
  [~,order]=sort(max((hi(cand,:)-lo(cand,:))./u,[],2),'descend');
  selected=cand(order(1:min(batch,end)));
  start=at;
  for parent=selected(:)'
   rows=pool{parent};box=H(parent,:);
   d=1+(cy(rows,1)>box(1)/2+box(2)/2)+2*(cy(rows,2)>box(3)/2+box(4)/2);
   t=unique(d);
   if numel(t)<2,eligible(parent)=false;continue,end
   active(parent)=false;pool{parent}=[];
   for k=t(:)'
    at=at+1;pool{at}=rows(d==k);
   end
  end
  assert(at>start && at<=M)
  stats(start+1:at)
  assert(nnz(active)<=limit)
 end
 stops(j)=numel(ids);max_gap(j)=max(gap);
end
T=table(tols(:),stops,max_gap,'VariableNames',{'target','cells','maximum_relative_gap'});
G=H(ids,:);pop=pop(ids);labels=zeros(N,1,'uint32');
for i=1:numel(ids)
 a=pool{ids(i)};
 assert(~any(labels(a)) && all(cy(a,1)>=G(i,1)&cy(a,1)<=G(i,2)&cy(a,2)>=G(i,3)&cy(a,2)<=G(i,4)))
 labels(a)=i;
end
assert(all(labels>0))
 function stats(who)
  for ii=who
   x=cy(pool{ii},:);w=sum(x(:,3));pr=x(:,3)/w;
   box=[min(x(:,1)),max(x(:,1)),min(x(:,2)),max(x(:,2))];pt=[0,0];
   for col=1:2
    mag=max(abs(x(:,col)));
    if mag>0
     unit=x(:,col)/mag;
     pt(col)=min(max(sum(pr.*unit),min(unit)),max(unit))*mag;
    end
    pt(col)=min(max(pt(col),box(2*col-1)),box(2*col));
   end
   if pt(1)>pt(2)
    c=min(max(pt(1)/2+pt(2)/2,max(box([1,3]))),min(box([2,4])));
    pt=[c,c];
   end
   H(ii,:)=[box,w,pt];
   active(ii)=true;pop(ii)=size(x,1);eligible(ii)=size(x,1)>1 && (box(1)<box(2) || box(3)<box(4));
  end
  for ix=1:numel(f)
   vals=f{ix}(H(who,1:4));
   lo(who,ix)=H(who,5).*fatigue_phi(max(0,vals(:,3)-vals(:,2)));
   hi(who,ix)=H(who,5).*fatigue_phi(max(0,vals(:,4)-vals(:,1)));
  end
 end
end
