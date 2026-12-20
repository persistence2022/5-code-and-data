function [lo,hi]=order_strip_bounds(inner,outer,law)
inner=inner(:);outer=outer(:);n=numel(inner)-1;
assert(n>=1 && numel(outer)==n+1 && all(inner>=outer));
assert(all(outer>=0 & inner<=n+1) && all(diff(inner)>=0 & diff(outer)>=0))
assert(all(inner==fix(inner) & outer==fix(outer)))
x=(0:n)'/n;
switch char(law)
 case 'uniform'
  f=x;
 case 'triangular'
  f=2*x.^2; j=x>0.5; f(j)=1-2*(1-x(j)).^2;
 otherwise
  error('Unknown marginal law')
end
lo=cut_value(f,min(n,inner(2:end)));
hi=cut_value(f,max(0,outer(1:end-1)-1));
assert(all(lo<=hi+1e-13) && all(lo>=-1e-13) && all(hi<=1+1e-13))
end
function p=cut_value(f,k)
c=f(k+1);p=[sum(diff(f).*(1-c)),1-max([0;c-f(1:end-1)])];
assert(p(1)<=p(2)+1e-13)
end
