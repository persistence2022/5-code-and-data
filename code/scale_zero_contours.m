function C=scale_zero_contours(output)
root=fileparts(fileparts(mfilename('fullpath')));
S=load_study_inputs(root);
T=readtable(fullfile(root,'results','scale_dependence','scale_dependence.csv'),'TextType','string');
e=0.001;lo=1-e;hi=1+e;w=S.cy(:,3);m=90*.2^(1/3);
C=table;
for h=1:2
 name="TC"+h+"-18";
 j=find([S.curves.hotspot]==name & [S.curves.beta]==1);
 i=find([S.curves.hotspot]==name & [S.curves.beta]==0.5);
 assert(isscalar(i)&&isscalar(j))
 A=response_range(S.curves(i),S.cy(:,1),S.cy(:,2));
 B=response_range(S.curves(j),S.cy(:,1),S.cy(:,2));
 ref=sum(w.*fatigue_phi(B));
 t=T(T.hotspot==name & T.beta_A==0.5 & T.beta_B==1 & T.epsilon==e,:);
 assert(height(t)==1 && ref>0 && t.free_min_pct<0 && t.free_max_pct>0 && t.common_resolved==1)
 f=terms(A,w,m,lo,hi,ref);
 g=terms(B,w,m,lo,hi,ref);
 absres=@(a,b) f(a)-g(b);
 assert(abs(100*absres(lo,hi)-t.free_min_pct)<1e-8)
 assert(abs(100*absres(hi,lo)-t.free_max_pct)<1e-8)
 p=max(f(lo),g(lo));q=min(f(hi),g(hi));assert(p<q)
 x0=invfun(f,p,lo,hi);x1=invfun(f,q,lo,hi);
 n=8;
 while true
  a=linspace(x0,x1,n+1)';
  b=arrayfun(@(x)invfun(g,f(x),lo,hi),a);
  r=arrayfun(absres,a,b);
  mid=arrayfun(absres,(a(1:end-1)+a(2:end))/2,(b(1:end-1)+b(2:end))/2);
  if max(abs([r;mid]))<1e-10,break;end
  n=2*n;assert(n<=16384)
 end
 assert(all(diff(b)>0) && min(b)>=lo && max(b)<=hi)
 H=table(repmat(name,numel(a),1),a,b,100*(a-1),100*(b-1),r,'VariableNames', ...
 {'hotspot','scale_A','scale_B','change_A_pct','change_B_pct','contrast_over_nominal'});
 C=[C;H];
end
if nargin
 assert(~isfile(output),'Specify a new file.')
 writetable(C,output)
end
end
function fun=terms(r,w,m,l,u,D)
k=m./r;j=k<=l;v=k>l&k<=u;
b=sum(w(j).*(r(j)/90).^3/2e6)/D;
a=sum(w(k>l).*(r(k>l)/m).^5/1e7)/D;
p=w(v).*(r(v)/m).^5/1e7/D;q=w(v).*(r(v)/90).^3/2e6/D;z=k(v);
fun=@(t)(a-sum(p(z<=t)))*t^5+(b+sum(q(z<=t)))*t^3;
end
function x=invfun(f,y,l,u)
if y<=f(l),x=l;return;end
if y>=f(u),x=u;return;end
for k=1:52
 x=(l+u)/2;
 if f(x)<y,l=x;else,u=x;end
end
x=(l+u)/2;
end
