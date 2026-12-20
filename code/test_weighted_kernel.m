function result=test_weighted_kernel()
A=struct('x',[0;.03710883187702887;.7480445064031715;.876514231288803;1],...
 'y',[0;127.03598420807333;186.57102274895868;203.3522167210294;338.26825147599044],'factor',0);
B=struct('x',[0;.09506537623962678;.7948436045006639;.8570509104710368;1],...
 'y',[0;58.680673249662206;60.662307867422676;185.88265733411353;247.82809875793134],'factor',1);
G=[.5498518250961629,.633196195589334,.041413925630699344,.7732234581745597,1,.5498518250961629,.5498518250961629];
r=(B.y(3)-B.y(2))/(B.x(3)-B.x(2))*(G(4)-G(1));rk=90*.2^(1/3);expected=-1e-7*(r/rk)^5;
[L,U]=sharp_box_bounds(A,B,G);[LR,UR]=sharp_box_bounds(B,A,G);
err=max(abs([L-expected,U,LR,UR+expected]))/abs(expected);
A.factor=1e-14;point=G;point([2,3])=point([1,4]);point([6,7])=point([1,4]);
ra=interp1(A.x,A.y,point(3))-interp1(A.x,A.y,point(1));rb=r;
ref=1e-7*(A.factor*(ra/rk)^5-B.factor*(rb/rk)^5);
[lp,up]=sharp_box_bounds(A,B,point);scale=1e-7*(A.factor*(ra/rk)^5+B.factor*(rb/rk)^5);
weak=max(abs([lp-ref,up-ref]))/scale;
result=struct('passed',max(err,weak)<=1e-10,'zero_factor_normalized_error',err,'weak_factor_normalized_error',weak,'criterion',1e-10,'scope','Analytic inactive-term extrema, reversal, and weak-factor point regression');
assert(result.passed,'weighted_kernel:regression','Weighted kernel regression failed.');
end
