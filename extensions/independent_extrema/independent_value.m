function h=independent_value(A,B,W)
ra=integrated(A,W); rb=integrated(B,W);
h=A.factor*law(ra)-B.factor*law(rb);
end
function r=integrated(C,W)
lo=min(W,[],2); hi=max(W,[],2);
overlap=max(0,min(hi,C.x(2:end)')-max(lo,C.x(1:end-1)'));
r=(overlap*(diff(C.y)./diff(C.x))).*sign(W(:,2)-W(:,1));
end
function y=law(r)
z=max(0,r)/(90*0.2^(1/3)); y=1e-7*z.^3; j=z<1; y(j)=1e-7*z(j).^5;
end
