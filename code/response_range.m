function r=response_range(c,u,v)
assert(isequal(size(u),size(v)) && isreal(u) && isreal(v));
outSize=size(u);u=double(u(:));v=double(v(:));x=c.x(:);y=c.y(:);
assert(numel(x)==numel(y) && numel(x)>=2 && all(diff(x)>0));
assert(all(isfinite(u)) && all(isfinite(v)) && all(isfinite(x)) && all(isfinite(y)));
a=min(u,v);b=max(u,v);
assert(all(a>=x(1) & b<=x(end)),'response_range:extrapolation','PWL range endpoints outside supplied domain.');
iu=discretize(a,x);iv=discretize(b,x);slope=diff(y)./diff(x);
r=zeros(size(u));same=iu==iv;
r(same)=slope(iu(same)).*(b(same)-a(same));
cross=~same;
if any(cross)
    i=iu(cross);j=iv(cross);
    r(cross)=slope(i).*(x(i+1)-a(cross)) ...
        +(y(j)-y(i+1))+slope(j).*(b(cross)-x(j));
end
r(u>v)=-r(u>v);r(u==v)=0;r=reshape(r,outSize);
end
