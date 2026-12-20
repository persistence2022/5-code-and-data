function run_coupling_limits(runId,mode,orderId)
if nargin<2,mode='full';end
if nargin<3,orderId='order_probability';end
for nm={runId,orderId}
 assert(~isempty(regexp(nm{1},'^[a-zA-Z0-9_-]+$','once')))
end
assert(any(strcmp(mode,{'fixture','smoke','full'})))
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);
assert(~isfolder(out) && ~isfile(out))
for k=1:3
 A=[1 2 1];B=[1 1 2];c=coeff(A(k),B(k));
 if k==1,v=[.5 1 2/3 1];else,v=[.5625 .75 27/32 .9];end
 assert(max(abs(c-v))<1e-12)
end
for kind=["uniform","triangular"]
 n=32;j=(0:n)';
 assert(infima(j,j,kind)*[1;0]==0)
 assert(all(infima(zeros(size(j)),zeros(size(j)),kind)==1))
 assert(all(infima((n+1)*ones(size(j)),(n+1)*ones(size(j)),kind)==0))
end
if strcmp(mode,'fixture'),disp('Analytic fixtures passed');return,end
S=load_study_inputs(root);C=S.curves;w=S.cy(:,3);
in=fullfile(root,'results',orderId);
R=readtable(fullfile(in,'order_probability.csv'),'TextType','string');
H=readtable(fullfile(in,'order_frontiers.csv'),'TextType','string');
B=readtable(fullfile(root,'results','scale_dependence','scale_dependence.csv'),'TextType','string');
M=readtable(fullfile(root,'extensions','scale_robustness','results','scale_sensitivity','scale_margins.csv'),'TextType','string');
assert(height(R)==152 && height(H)==16400 && height(B)==240 && height(M)==30)
z=zeros(numel(w),12);
for i=1:12
 z(:,i)=response_range(C(i),S.cy(:,1),S.cy(:,2))/(90*.2^(1/3));
end
Tab=R(:,1:11);
V=zeros(height(R),4);
for i=1:height(R)
 r=R(i,:);
 if r.builder=="record"
  common=B(B.pair_id==r.pair_id & B.epsilon==r.epsilon,:);
  assert(height(common)==1 && common.common_resolved && common.common_min_pct*common.common_max_pct>0)
  assert(common.hotspot==r.hotspot && common.beta_A==r.beta_A && common.beta_B==r.beta_B)
  assert((common.common_min_pct>0)==(r.beta_A==r.beta_high))
  continue
 end
 y=H(H.pair_id==r.pair_id & H.epsilon==r.epsilon & H.builder==r.builder & H.cells==r.cells,:);
 assert(isequal(y.column,(0:r.intervals)') && all(y.beta_high==r.beta_high & y.beta_low==r.beta_low))
 a=y.inner_cut;b=y.outer_cut;
 v=infima(a,b,r.law);
 q=infima(ceil(a(1:2:end)/2),ceil(b(1:2:end)/2),r.law);
 assert(v(1)>=q(1)-1e-12 && v(2)<=q(2)+1e-12 && diff(v)<=.004)
 assert(v(1)<=r.product_upper+1e-12 && v(2)<=r.supremum_upper+1e-12)
 V(i,:)=[v q];
end
Tab=[Tab array2table(V,'VariableNames',{'infimum_lower','infimum_upper','coarse_infimum_lower','coarse_infimum_upper'})];
Z=cell(0);
for j=1:height(M)
 m=M(j,:);
 if strcmp(mode,'smoke') && ~ismember(j,[11 26]),continue,end
 h=m.A_index;l=m.B_index;
 if m.sign<0,t=h;h=l;l=t;end
 u=z(:,h);v=z(:,l);
 left=m.epsilon_lower;right=m.epsilon_upper;
 near=min([abs((1-left)*u-1);abs((1+left)*v-1);abs((1-right)*u-1);abs((1+right)*v-1)]);
 cross=sum(((1-left)*u>=1 & (1-right)*u<=1) | ((1+left)*v<=1 & (1+right)*v>=1));
 val0=@(x)sum(w.*(law((1-x)*u)-law((1+x)*v)));
 sc=m.D_A+m.D_B;
 assert(val0(left)>=-sc*1e-10 && val0(right)<=sc*1e-10)
 for k=1:40
  mid=left+(right-left)*.5;
  if mid<=left || mid>=right,break,end
  if val0(mid)>0,left=mid;else,right=mid;end
 end
 tie=(left+right)/2;err=abs(val0(tie))/sc;
 assert(err<1e-10)
 a=NaN;b=NaN;x=NaN;y=NaN;p=nan(1,4);
 if cross==0 && near>1e-12
  a=grad(w,u,1-tie);b=grad(w,v,1+tie);
  assert(a>0 && b>0)
  x=(a+b)/(2*a);y=(a+b)/(2*b);
  p=coeff(a,b);
 end
 Z{end+1}=struct('pair_id',j,'hotspot',char(C(h).hotspot),'beta_high',C(h).beta,'beta_low',C(l).beta,...
 'first_tie',tie,'normalized_residual',err,'rows_crossing_knee',cross,'knee_clearance',near,'derivative_high',a,'derivative_low',b,...
 'intercept_x',x,'intercept_v',y,'leading_uniform_independent',p(1),'leading_uniform_maximum',p(2),...
 'leading_triangular_independent',p(3),'leading_triangular_maximum',p(4));
end
T=struct2table([Z{:}]);
fprintf('Infima: %d cases. Largest width %.10g\n',height(Tab),max(V(:,2)-V(:,1)))
fprintf('First ties: %d, smooth %d. Maximum residual %.10g\n',height(T),sum(isfinite(T.derivative_high)),max(T.normalized_residual))
if strcmp(mode,'smoke'),return,end
mkdir(out)
writetable(Tab,fullfile(out,'coupling_infimum.csv'))
writetable(T,fullfile(out,'onset_coefficients.csv'))
end
function out=infima(inside,outside,kind)
n=numel(inside)-1;x=(0:n)'/n;
if kind=="uniform",f=x;else,assert(kind=="triangular");f=2*x.^2;i=x>.5;f(i)=1-2*(1-x(i)).^2;end
a=min(n,inside(2:end));b=max(0,outside(1:end-1)-1);
assert(all(a>=b & b>=0))
out=[max([0;f(2:end)-f(a+1)]) max([0;f(2:end)-f(b+1)])];
end
function p=coeff(a,b)
x=(a+b)/(2*a);y=(a+b)/(2*b);
p=[x*y/2 min(x,y) 2*x^2*y^2/3 2*x^2*y^2/(x^2+y^2)];
end
function t=law(z)
t=1e-7*min(z.^3,z.^5);
end
function s=grad(w,z,t)
r=t*z;m=r<1;
s=1e-7*(5*t^4*sum(w(m).*z(m).^5)+3*t^2*sum(w(~m).*z(~m).^3));
end
