function run_fixed_placement(runId,mode,orderId,limitId,baseId)
if nargin<2,mode='full';end
if nargin<3,orderId='order_probability';end
if nargin<4,limitId='coupling_limits';end
if nargin<5,baseId='preload_analysis';end
for nm={runId,orderId,limitId,baseId}
 assert(~isempty(regexp(nm{1},'^[a-zA-Z0-9_-]+$','once')))
end
assert(any(strcmp(mode,{'fixture','smoke','full'})))
root=fileparts(fileparts(mfilename('fullpath')));
dest=fullfile(root,'results',runId);assert(~isfolder(dest) && ~isfile(dest))
k=(0:16)';[p,q]=allbounds(k,k,"uniform");assert(p(3)==0 && q(3)==2/16 && p(2)==15/16 && q(2)==1)
if strcmp(mode,'fixture'),disp('Fixed-placement cut test passed');return,end
S=load_study_inputs(root);C=S.curves;n=262144;
src=fullfile(root,'results',baseId);
sig=study_signature(root);assert(strcmp(jsondecode(fileread(fullfile(src,'signature.json'))).sha256,sig.sha256))
P=readtable(fullfile(root,'results',orderId,'order_probability.csv'),'TextType','string');
H=readtable(fullfile(root,'results',orderId,'frontier_extrema.csv'),'TextType','string');
R=readtable(fullfile(root,'results',limitId,'coupling_infimum.csv'),'TextType','string');
assert(isequal(P(:,1:11),R(:,1:11)) && height(P)==152)
ii=find(P.builder~="record" & P.epsilon==.001 & P.law=="uniform");
assert(numel(ii)==8)
if strcmp(mode,'smoke'),ii=ii(1);n=4096;end
W={};T={};tol=1e-10;
for ix=ii'
 m=P(ix,:);
 A=C([C.hotspot]==m.hotspot & [C.beta]==m.beta_high);B=C([C.hotspot]==m.hotspot & [C.beta]==m.beta_low);
 assert(isscalar(A)&&isscalar(B))
 b=load(fullfile(src,sprintf('archive_%s_%d.mat',m.builder,m.cells)),'G');G=b.G;
 [lo,~,di]=sharp_box_bounds(A,B,G);u=di.argmin(:,1);v=di.argmin(:,2);w=G(:,5);
 assert(all(u>=G(:,1) & u<=G(:,2) & v>=G(:,3) & v<=G(:,4) & u<=v & w>0))
 ra=response_range(A,u,v);rb=response_range(B,u,v);val=w'*(fatigue_phi(ra)-fatigue_phi(rb));
 scale=damage_values(A,S.cy)+damage_values(B,S.cy);
 cond=@(r)r.pair_id==m.pair_id & r.builder==m.builder & r.cells==m.cells;
 h=H(cond(H),:);assert(height(h)==2 && max(abs(val-h.center))<=tol*scale)
 err=w'*abs(fatigue_phi(ra)-fatigue_phi(rb)-lo)/scale;assert(err<=tol)
 t=m(ones(height(G),1),{'pair_id','hotspot','builder','cells','beta_high','beta_low'});
 t.label=(1:height(G))';t.lower_kNm=u;t.upper_kNm=v;t.mass=w;W{end+1}=t;
 for e=[.0005 .001]
  f=1-e+(2*e/n)*(0:n)';
  a=powercurve(ra,w,f);b=powercurve(rb,w,f);assert(all(diff(a)>0) && all(diff(b)>0))
  assert(abs(a(n/2+1)-b(n/2+1)-val)<=tol*scale)
  inner=discretize(a+tol*scale,[-inf;b;inf])-1;
  outer=discretize(a-tol*scale,[-inf;b;inf],'IncludedEdge','right')-1;
  for j=find(cond(P)&P.epsilon==e)'
   r=P(j,:);[L,U]=allbounds(inner,outer,r.law);
   Z=[r.product_upper r.supremum_upper R.infimum_upper(j)];
   assert(all(L<=Z+1e-12))
   if strcmp(mode,'full'),assert(all(U-L<=2e-5)),end
   t=r(:,1:11);t.intervals=n;t.unit_contrast=val;t.witness_error=err;
   vals=[L(1) U(1) L(2) U(2) L(3) U(3) max(0,Z-L)];
   T{end+1}=[t array2table(vals,'VariableNames',{'product_lower','product_upper','supremum_lower','supremum_upper','infimum_lower','infimum_upper','product_gap_cap','supremum_gap_cap','infimum_gap_cap'})];
  end
 end
end
R=vertcat(T{:});Y=vertcat(W{:});
fprintf('Rows, locations %d %d. Maximal upper gaps %.9g %.9g %.9g\n',height(R),height(Y),max(R.product_gap_cap),max(R.supremum_gap_cap),max(R.infimum_gap_cap))
if strcmp(mode,'smoke'),return,end
assert(height(R)==32 && height(Y)==8704)
mkdir(dest)
writetable(R,fullfile(dest,'fixed_order.csv'))
writetable(Y,fullfile(dest,'placement.csv'))
fid=fopen(fullfile(dest,'placement.bin'),'w','ieee-le');assert(fid>=0)
k=fwrite(fid,Y{:,8:10}','double');fclose(fid);assert(k==8704*3)
end
function v=powercurve(r,w,g)
z=r/(90*.2^(1/3));[b,ord]=sort(1./z);z=z(ord);w=w(ord);
p=[0;cumsum(w.*z.^3*1e-7)];q=[flipud(cumsum(flipud(w.*z.^5*1e-7)));0];
[k,j]=unique(b,'last');id=[0;j]+1;
[~,j]=histc(g,[-inf;k]);ind=id(j);
v=g.^3.*p(ind)+g.^5.*q(ind);
end
function [a,b]=allbounds(i,o,s)
[a,b]=order_strip_bounds(i,o,s);
n=numel(i)-1;x=(0:n)'/n;
if s=="uniform",f=x;else,f=2*x.^2;k=x>.5;f(k)=1-2*(1-x(k)).^2;end
a(3)=max([0;f(2:end)-f(min(n,i(2:end))+1)]);
b(3)=max([0;f(2:end)-f(max(0,o(1:end-1)-1)+1)]);
end
