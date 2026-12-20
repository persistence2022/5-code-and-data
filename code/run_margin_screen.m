function run_margin_screen(runId,probabilityId)
if nargin<2,probabilityId='order_probability';end
assert(~isempty(regexp(runId,'^[a-zA-Z0-9_-]+$','once')) && ~isempty(regexp(probabilityId,'^[a-zA-Z0-9_-]+$','once')))
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'results',runId);
assert(~isfolder(out),'Choose an unused run identifier.')
P=readtable(fullfile(root,'results',probabilityId,'order_probability.csv'),'TextType','string');
M=readtable(fullfile(root,'extensions','scale_robustness','results','scale_sensitivity','scale_margins.csv'),'TextType','string');
assert(height(M)==30 && height(P)==152)
S=load_study_inputs(root);C=S.curves;w=S.cy(:,3);
rk=90*.2^(1/3);z=zeros(numel(w),12);
for i=1:12
 z(:,i)=response_range(C(i),S.cy(:,1),S.cy(:,2))/rk;
end
items={};tol=1e-10;
for e=[.0005 .001]
 b=zeros(12,2);nc=zeros(12,1);
 for i=1:12
  [b(i,:),nc(i)]=sloperange(z(:,i),w,e);
 end
 for j=1:30
  row=M(j,:);k=row.A_index;l=row.B_index;
  assert(C(k).hotspot==row.hotspot && C(k).beta==row.beta_A && C(l).beta==row.beta_B && C(l).hotspot==row.hotspot)
  if row.sign<0,h=l;g=k;else,h=k;g=l;end
  check=@(a)sum(w.*(phi((1-a)*z(:,h))-phi((1+a)*z(:,g))));
  assert(check(0)>0 && check(row.epsilon_lower)>=-tol*(row.D_A+row.D_B) && check(row.epsilon_upper)<=tol*(row.D_A+row.D_B))
  rec=P(P.pair_id==row.pair_id&P.epsilon==e&P.builder=="record",:);
  assert(height(rec)==2 && all(rec.beta_high==C(h).beta & rec.beta_low==C(g).beta))
  a=rec(rec.law=="uniform",:);t=rec(rec.law=="triangular",:);
  delta=max(abs([b(h,1)/b(g,2) b(h,2)/b(g,1)]-1));
  rlo=max(0,1-row.epsilon_upper/e);rhi=max(0,1-row.epsilon_lower/e);
  qlo=max(0,1-delta/2)*rlo;qhi=rhi;
  if delta>=1,qlo=0;phi1=1;else,phi1=min(1,.5*rhi^2/(1-delta));end
  if delta<1
   r2=rhi*(1+delta/(2*(1-delta)));
   tri=[triangular_area(qlo) triangular_area(r2)];
  else
   tri=[0 1];
  end
  prob=[.5*qlo^2 phi1 qlo qhi qlo^2 qhi^2 tri];
  if rhi==0,prob=zeros(1,8);end
  test=[a.product_lower,a.product_upper,a.supremum_lower,a.supremum_upper,t.supremum_lower,t.supremum_upper,t.product_lower,t.product_upper];
  assert(all(prob(1:2:end)<=test(2:2:end)+1e-12 & prob(2:2:end)>=test(1:2:end)-1e-12))
  assert(a.product_upper>=.5*a.supremum_lower^2-1e-12 && t.supremum_upper>=a.supremum_lower^2-1e-12)
  if delta<1,assert(a.product_lower<=.5*a.supremum_upper^2/(1-delta)+1e-12);end
  res=struct('pair_id',row.pair_id,'hotspot',char(row.hotspot),'beta_A',row.beta_A,'beta_B',row.beta_B,...
   'epsilon',e,'beta_high',C(h).beta,'beta_low',C(g).beta,'critical_lower',row.epsilon_lower,'critical_upper',row.epsilon_upper,...
   'high_min',b(h,1),'high_max',b(h,2),'low_min',b(g,1),'low_max',b(g,2),'switches_high',nc(h),'switches_low',nc(g),...
   'slope_deviation',delta,'uniform_product_floor',prob(1),'uniform_product_cap',prob(2),...
   'uniform_supremum_floor',prob(3),'uniform_supremum_cap',prob(4),'triangular_supremum_floor',prob(5),'triangular_supremum_cap',prob(6),...
   'triangular_product_floor',prob(7),'triangular_product_cap',prob(8));
  items{end+1}=res;
 end
end
T=struct2table([items{:}]);
assert(height(T)==60)
mkdir(out);writetable(T,fullfile(out,'margin_screen.csv'));
fprintf('Pairs by amplitude: %d. Largest deviation %.10g. Largest uniform supremum bracket %.10g.\n',height(T),max(T.slope_deviation),max(T.uniform_supremum_cap-T.uniform_supremum_floor))
end
function h=phi(z)
h=1e-7*min(z.^5,z.^3);
end
function [b,n]=sloperange(z,w,e)
s=1./z;v=unique([1-e;s(s>1-e&s<1+e);1+e]);n=numel(v)-2;
lo=inf;hi=0;
for k=1:numel(v)-1
 i=s>(v(k)+v(k+1))/2;
 c=1e-7*[5*sum(w(i).*z(i).^5),3*sum(w(~i).*z(~i).^3)];
 q=[v(k);v(k+1)];
 d=c(1)*q.^4+c(2)*q.^2;
 lo=min(lo,d(1));hi=max(hi,d(2));
end
assert(lo>0 && hi>=lo)
b=[lo*(1-1e-10),hi*(1+1e-10)];
end
function p=triangular_area(q)
if q>=2,p=1;return,end
if q<=0,p=0;return,end
a=min(q,2-q);v=max(0,2*a-(0:4));
p=([1 -4 6 -4 1]*(v.^4)')/24;
if q>1,p=1-p;end
end
