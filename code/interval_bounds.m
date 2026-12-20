function Q=interval_bounds(A,B,G)
a=factor(A);b=factor(B);
[al,au,ar]=ranges(A,G);[bl,bu,br]=ranges(B,G);w=G(:,5);
fa0=a*fatigue_phi(al);fa1=a*fatigue_phi(au);fb0=b*fatigue_phi(bl);fb1=b*fatigue_phi(bu);
oldL=fa0-fb1;oldU=fa1-fb0;centre=a*fatigue_phi(ar)-b*fatigue_phi(br);
domainLo=max(A.x(1),B.x(1));domainHi=min(A.x(end),B.x(end));
x=unique([domainLo;A.x(:);B.x(:);domainHi]);x=x(x>=domainLo & x<=domainHi);ya=interp1(A.x,A.y,x);yb=interp1(B.x,B.y,x);
[dul,duu]=affineExtrema(x,ya-yb,G(:,1),G(:,2));[dvl,dvu]=affineExtrema(x,ya-yb,G(:,3),G(:,4));
delta=max(abs(dvl-duu),abs(dvu-dul));
[au0,au1,bu0,bu1,du]=slopes(x,ya,yb,G(:,1),G(:,2),a,b);
[av0,av1,bv0,bv1,dv]=slopes(x,ya,yb,G(:,3),G(:,4),a,b);
[pa0,pa1]=primeExtrema(al,au);[pb0,pb1]=primeExtrema(bl,bu);
guStandard=max(abs(a*au0.*pa0-b*bu1.*pb1),abs(a*au1.*pa1-b*bu0.*pb0));
gvStandard=max(abs(a*av0.*pa0-b*bv1.*pb1),abs(a*av1.*pa1-b*bv0.*pb0));
rk=90*.2^(1/3);rlo=min(al,bl);rhi=max(au,bu);
knee=rlo<rk & rhi>=rk & delta>0;dd=secondMax(rlo,rhi).*delta+2e-7/rk*knee;
gu=min(a*au1.*dd+pb1.*du,b*bu1.*dd+pa1.*du);
gv=min(a*av1.*dd+pb1.*dv,b*bv1.*dd+pa1.*dv);
ru=max(G(:,6)-G(:,1),G(:,2)-G(:,6));rv=max(G(:,7)-G(:,3),G(:,4)-G(:,7));
rs=guStandard.*ru+gvStandard.*rv;rc=gu.*ru+gv.*rv;
lo=[oldL,max(oldL,centre-rs),max(oldL,centre-rc)];
hi=[oldU,min(oldU,centre+rs),min(oldU,centre+rc)];
if a==b && isequal(ya,yb),lo(:,2:3)=0;hi(:,2:3)=0;end
scale=sum(w.*(fa1+fb1));pad=64*eps*(size(G,1)+100)*scale;
L=w'*lo-pad;U=w'*hi+pad;
if a==b && isequal(ya,yb),L(2:3)=0;U(2:3)=0;end
Q=struct('lower',L,'upper',U,'box_lower',lo,'box_upper',hi,'B_lower',sum(w.*fb0),'B_upper',sum(w.*fb1),'A_upper',sum(w.*fa1),'padding',pad,'centre',centre,'gradient_u',gu,'gradient_v',gv,'knee_possible',knee,'scale',scale,'factor_A',a,'factor_B',b,'component_semantics','A_upper and B_lower/upper include kernel factors');
end
function [l,h,r]=ranges(c,G)
l=max(0,response_range(c,G(:,2),G(:,3)));
h=max(0,response_range(c,G(:,1),G(:,4)));
r=max(0,response_range(c,G(:,6),G(:,7)));
assert(all(isfinite([l h r]),'all'));
end
function [l,h]=affineExtrema(x,y,a,b)
u=interp1(x,y,a);v=interp1(x,y,b);l=min(u,v);h=max(u,v);
for j=2:numel(x)-1,m=a<x(j)&b>x(j);l(m)=min(l(m),y(j));h(m)=max(h(m),y(j));end
end
function [a0,a1,b0,b1,d1]=slopes(x,a,b,l,h,fa,fb)
aa=diff(a)./diff(x);bb=diff(b)./diff(x);a0=inf(size(l));b0=a0;a1=zeros(size(l));b1=a1;d1=a1;
for j=1:numel(aa)
 m=l<x(j+1)&h>x(j);a0(m)=min(a0(m),aa(j));a1(m)=max(a1(m),aa(j));b0(m)=min(b0(m),bb(j));b1(m)=max(b1(m),bb(j));d1(m)=max(d1(m),abs(fa*aa(j)-fb*bb(j)));
end
z=l==h;a0(z)=0;b0(z)=0;
end
function [lo,hi]=primeExtrema(a,b)
rk=90*.2^(1/3);lo=inf(size(a));hi=zeros(size(a));
m=a<rk;lo(m)=5*a(m).^4/(1e7*rk^5);hi(m)=5*min(b(m),rk).^4/(1e7*rk^5);
m=b>=rk;lo(m)=min(lo(m),3*max(a(m),rk).^2/(2e6*90^3));hi(m)=max(hi(m),3*b(m).^2/(2e6*90^3));
end
function y=secondMax(a,b)
rk=90*.2^(1/3);y=zeros(size(a));m=a<rk;y(m)=20*min(b(m),rk).^3/(1e7*rk^5);m=b>=rk;y(m)=max(y(m),6*b(m)/(2e6*90^3));
end
function f=factor(c)
f=1;if isfield(c,'factor'),f=c.factor;end
validateattributes(f,{'numeric'},{'scalar','real','finite','nonnegative'});f=double(f);
end
