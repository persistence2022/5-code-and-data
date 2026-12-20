function M=test_independent_modules(C,opt)
names={};errors=[];limits=[];rng(941173,'twister');
maxReconstruction=0;maxConvex=0;maxUnity=0;maxChild=0;
for t=1:160
 ra=2*rand(1,3);rb=2*rand(1,3);a=rand;b=rand;p=3+2*mod(t,2);q=3+2*mod(floor(t/2),2);
 [c,I]=bernstein_coefficients(ra,p,a,rb,q,b);lambda=rand(20,3);lambda=lambda./sum(lambda,2);
 W=zeros(20,21);
 for j=1:21,W(:,j)=factorial(5)/prod(factorial(I(j,:)))*prod(lambda.^I(j,:),2);end
 val=a*(lambda*ra').^p-b*(lambda*rb').^q;hat=W*c;
 sc=max(1,max(abs(val)));maxReconstruction=max(maxReconstruction,max(abs(val-hat))/sc);
 maxUnity=max(maxUnity,max(abs(sum(W,2)-1)));
 maxConvex=max([maxConvex;(min(c)-val)/sc;(val-max(c))/sc]);
 V=[1 0 0;.5 .5 0;0 0 1];cc=bernstein_coefficients(V*ra',p,a,V*rb',q,b);
 exact=a*(lambda*V*ra').^p-b*(lambda*V*rb').^q;
 maxChild=max(maxChild,max(abs(W*cc-exact))/max(1,max(abs(exact))));
end
add('coefficient_reconstruction_160',maxReconstruction,2e-13);
add('partition_of_unity',maxUnity,2e-14);add('coefficient_convex_hull',maxConvex,2e-14);add('subdivision_polynomial_equality',maxChild,2e-13);
maxArea=0;maxPoly=0;maxFeas=0;
for k=1:numel(C)
 casePoly=0;
 [T,A,B,g,tr,md]=independent_mesh(C(k).A,C(k).B,C(k).G);
 maxArea=max(maxArea,md.area_error);S=abs(independent_value(C(k).A,zero(C(k).B),C(k).G([1 4])))-independent_value(zero(C(k).A),C(k).B,C(k).G([1 4]));if S==0,S=1;end
 for j=1:size(T,1)
  V=reshape(T(j,1:6),2,3)';W=[V;mean(V,1)]; physical=tr(1)+tr(2)*W;
  vals=independent_value(C(k).A,C(k).B,physical)/S;
  ra=[T(j,7:9) mean(T(j,7:9))];rb=[T(j,10:12) mean(T(j,10:12))];
  pol=1e-7/S*(C(k).A.factor*ra.^T(j,13)-C(k).B.factor*rb.^T(j,14));
  casePoly=max(casePoly,max(abs(vals-pol')));maxPoly=max(maxPoly,casePoly);
  maxFeas=max([maxFeas;g(1)-W(:,1);W(:,1)-g(2);g(3)-W(:,2);W(:,2)-g(4);W(:,1)-W(:,2)]);
 end
 add(['piece_' C(k).id],casePoly,2048*eps);
end
add('all_cases_mesh_area',maxArea,2e-12);add('all_cases_piece_reconstruction',maxPoly,2048*eps);add('all_cases_feasibility',maxFeas,2e-14);
M=table(string(names(:)),errors(:),limits(:),errors(:)<=limits(:),'VariableNames',{'test','error','limit','passed'});
 function add(name,err,lim),names{end+1}=name;errors(end+1)=err;limits(end+1)=lim;end
end
function C=zero(C),C.factor=0;end
