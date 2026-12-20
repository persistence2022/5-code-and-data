function [b,I] = bernstein_coefficients(rA,p,a,rB,q,bfactor)
persistent I5 I3 E35
if isempty(I5)
 I5=indices(5); I3=indices(3); E35=zeros(21,10);
 for i=1:21
  for j=1:10
   if all(I3(j,:)<=I5(i,:))
    E35(i,j)=prod(arrayfun(@(x,y)nchoosek(x,y),I5(i,:),I3(j,:)))/nchoosek(5,3);
   end
  end
 end
end
I=I5;
if p==5, ca=prod(rA(:)'.^I5,2); else, ca=E35*prod(rA(:)'.^I3,2); end
if q==5, cb=prod(rB(:)'.^I5,2); else, cb=E35*prod(rB(:)'.^I3,2); end
b=a*ca-bfactor*cb;
end
function I=indices(n)
I=zeros((n+1)*(n+2)/2,3); k=0;
for i=0:n, for j=0:n-i, k=k+1; I(k,:)=[i j n-i-j]; end,end
end
