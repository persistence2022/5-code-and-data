function [T,A,B,g,transform,diag] = independent_mesh(A,B,G)
x0=min(G([1 3])); span=max(G([2 4]))-x0;
if span==0,span=1;end
transform=[x0 span]; A.x=(A.x(:)-x0)/span; B.x=(B.x(:)-x0)/span;
A.y=A.y(:); B.y=B.y(:); g=(G(1:4)-x0)/span;
kn=unique([A.x;B.x]); ub=unique([g(1);kn(kn>g(1)&kn<g(2));g(2)]);
vb=unique([g(3);kn(kn>g(3)&kn<g(4));g(4)]);
T=zeros(0,14); pieces=0; area=0; kneeCross=0;
for i=1:max(1,numel(ub)-1)
 for j=1:max(1,numel(vb)-1)
  u=ub([i min(i+1,end)]); v=vb([j min(j+1,end)]); if u(1)>v(2),continue,end
  P=unique([u(1) v(1);u(2) v(1);u(2) v(2);u(1) v(2)],'rows','stable');
  P=clip(P,[-1 1 0]);
  if isempty(P),continue,end
  a=affine(A,u,v); b=affine(B,u,v);
  polygons={P};
  for c={a-[0 0 1],b-[0 0 1]}
   out={};
   for t=1:numel(polygons)
    R=polygons{t}; z=[R ones(size(R,1),1)]*c{1}';
    if any(z>0)&&any(z<0)
     out{end+1}=clip(R,c{1}); out{end+1}=clip(R,-c{1}); kneeCross=kneeCross+1;
    else, out{end+1}=R;
    end
   end
   polygons=out;
  end
  for t=1:numel(polygons)
   R=polygons{t}; if isempty(R),continue,end
   pieces=pieces+1;
   if size(R,1)>2, area=area+polyarea(R(:,1),R(:,2)); end
   c=mean(R,1); p=5-2*([c 1]*a'>=1); q=5-2*([c 1]*b'>=1);
   if size(R,1)==1, tris={R([1 1 1],:)};
   elseif size(R,1)==2,tris={R([1 2 2],:)};
   else
    tris=cell(size(R,1)-2,1); for s=2:size(R,1)-1,tris{s-1}=R([1 s s+1],:);end
   end
   for s=1:numel(tris)
    V=tris{s}; ra=zeros(3,1);rb=ra;
    for w=1:3,ra(w)=max(0,range(A,V(w,1),V(w,2)))/(90*.2^(1/3));rb(w)=max(0,range(B,V(w,1),V(w,2)))/(90*.2^(1/3));end
    T(end+1,:)=[reshape(V',1,6),ra',rb',p,q];
   end
  end
 end
end
P=clip(unique([g(1) g(3);g(2) g(3);g(2) g(4);g(1) g(4)],'rows','stable'),[-1 1 0]);
expected=0; if size(P,1)>2,expected=polyarea(P(:,1),P(:,2));end
diag=struct('pieces',pieces,'initial_triangles',size(T,1),'knee_crossings',kneeCross, ...
 'area',area,'expected_area',expected,'area_error',abs(area-expected));
assert(~isempty(T),'Independent mesh is empty.');
end
function c=affine(C,u,v)
su=slope(C,mean(u)); sv=slope(C,mean(v));
r=range(C,u(1),v(1)); rk=90*0.2^(1/3);
c=[-su sv r+su*u(1)-sv*v(1)]/rk;
end
function s=slope(C,z)
k=find(C.x<=z,1,'last');k=min(k,numel(C.x)-1);s=(C.y(k+1)-C.y(k))/(C.x(k+1)-C.x(k));
end
function r=range(C,u,v)
lo=min(u,v);hi=max(u,v); overlap=max(0,min(hi,C.x(2:end))-max(lo,C.x(1:end-1)));
r=sign(v-u)*sum(overlap.*diff(C.y)./diff(C.x));
end
function Q=clip(P,c)
if isempty(P),Q=P;return,end
f=[P ones(size(P,1),1)]*c';
if all(f>=0),Q=P;return,end
if all(f<0),Q=zeros(0,2);return,end
Q=zeros(0,2);n=size(P,1);
for k=1:n
 j=mod(k,n)+1;
 if f(k)>=0,Q(end+1,:)=P(k,:);end
 if (f(k)<0&&f(j)>0)||(f(k)>0&&f(j)<0)
  t=f(k)/(f(k)-f(j));Q(end+1,:)=P(k,:)+t*(P(j,:)-P(k,:));
 end
end
Q=unique(Q,'rows','stable');
end
