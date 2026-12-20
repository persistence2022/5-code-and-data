function [L,U,info] = sharp_box_bounds(A,B,G)
tStart=tic;
A=prepareCurve(A,'A'); B=prepareCurve(B,'B');
validateattributes(G,{'double'},{'2d','real','finite','ncols',7},mfilename,'G');
if any(G(:,1)>G(:,2) | G(:,3)>G(:,4) | G(:,1)>G(:,4))
    error('sharp_box_bounds:domain','Every box must have a nonempty feasible u<=v domain.');
end
domainLo=max(A.x(1),B.x(1)); domainHi=min(A.x(end),B.x(end));
if any(G(:,1)<domainLo | G(:,3)<domainLo | G(:,2)>domainHi | G(:,4)>domainHi)
    error('sharp_box_bounds:extrapolation','Box coordinates must lie inside both curve domains.');
end
N=size(G,1); L=inf(N,1); U=-inf(N,1);
argmin=nan(N,2); argmax=nan(N,2);
counts=zeros(N,11);
knots=unique([A.x;B.x]); Rk=90*0.2^(1/3);
sameRanges=A.factor==B.factor && isequal(A.x,B.x) && isequal(diff(A.y),diff(B.y));
if sameRanges || (A.factor==0 && B.factor==0)
    L(:)=0; U(:)=0;
    argmin=[G(:,1),max(G(:,1),G(:,3))];argmax=argmin;
else
    pointMask=G(:,1)==G(:,2) & G(:,3)==G(:,4);
    for k=find(pointMask)'
        uv=G(k,[1 3]);h=kernelDifference(A,B,uv,Rk);
        L(k)=h;U(k)=h;argmin(k,:)=uv;argmax(k,:)=uv;counts(k,1:2)=1;
    end
    for k=find(~pointMask)'
        box=G(k,1:4);
        uBreak=unique([box(1);knots(knots>box(1) & knots<box(2));box(2)]);
        vBreak=unique([box(3);knots(knots>box(3) & knots<box(4));box(4)]);
        nu=max(1,numel(uBreak)-1); nv=max(1,numel(vBreak)-1);
        for iu=1:nu
            ua=uBreak(iu);ub=uBreak(min(iu+1,end));du=ub-ua;
            aU=segmentSlope(A,(ua+ub)/2);bU=segmentSlope(B,(ua+ub)/2);
            for iv=1:nv
                va=vBreak(iv);vb=vBreak(min(iv+1,end));dv=vb-va;
                if ua>vb,continue,end
                counts(k,1)=counts(k,1)+1;
                aV=segmentSlope(A,(va+vb)/2);bV=segmentSlope(B,(va+vb)/2);
                ra=[rangeValue(A,ua,va),-aU*du,aV*dv];
                rb=[rangeValue(B,ua,va),-bU*du,bV*dv];
                if du==0 && dv==0
                    P=[0 0];
                elseif du==0
                    P=[0 0;0 1];
                elseif dv==0
                    P=[0 0;1 0];
                else
                    P=[0 0;1 0;1 1;0 1];
                end
                P=clipPolygon(P,[ua-va,du,-dv]);
                if isempty(P),continue,end
                pieces={P};
                pieces=splitPieces(pieces,ra-[Rk 0 0]);
                pieces=splitPieces(pieces,rb-[Rk 0 0]);
                for ip=1:numel(pieces)
                    P=pieces{ip};counts(k,2)=counts(k,2)+1;
                    centre=mean(P,1);
                    p=branch(affine(ra,centre),Rk);
                    q=branch(affine(rb,centre),Rk);
                    if size(P,1)==1
                        candidates=P;
                    else
                        candidates=P;
                        ne=size(P,1); if ne==2,ne=1;end
                        for ie=1:ne
                            Q0=P(ie,:);Q1=P(mod(ie,size(P,1))+1,:);
                            if isequal(Q0,Q1),continue,end
                            counts(k,3)=counts(k,3)+1;
                            [uv0,nproj]=feasiblePoint(Q0,ua,du,va,dv,box);
                            counts(k,7)=counts(k,7)+nproj;
                            zA=rangeValue(A,uv0(1),uv0(2))/Rk;
                            zB=rangeValue(B,uv0(1),uv0(2))/Rk;
                            delta=Q1-Q0;
                            dzA=(ra(2)*delta(1)+ra(3)*delta(2))/Rk;
                            dzB=(rb(2)*delta(1)+rb(3)*delta(2))/Rk;
                            [rootsHere,dg,reduced,excluded,fallback]=edgeRoots(zA,dzA,p,A.factor,zB,dzB,q,B.factor);
                            counts(k,9)=counts(k,9)+reduced;
                            counts(k,10)=counts(k,10)+excluded;
                            counts(k,11)=counts(k,11)+fallback;
                            counts(k,4)=counts(k,4)+numel(rootsHere);
                            counts(k,5)=counts(k,5)+dg.nearMultiple;
                            counts(k,6)=counts(k,6)+dg.bisections;
                            counts(k,8)=max(counts(k,8),dg.maxResidual);
                            if ~isempty(rootsHere)
                                candidates=[candidates;Q0+rootsHere(:).*delta];
                            end
                        end
                    end
                    for ic=1:size(candidates,1)
                        [uv,nproj]=feasiblePoint(candidates(ic,:),ua,du,va,dv,box);
                        counts(k,7)=counts(k,7)+nproj;
                        h=kernelDifference(A,B,uv,Rk);
                        if h<L(k),L(k)=h;argmin(k,:)=uv;end
                        if h>U(k),U(k)=h;argmax(k,:)=uv;end
                    end
                end
            end
        end
        if ~isfinite(L(k)) || ~isfinite(U(k))
            error('sharp_box_bounds:noCandidates','No finite candidate found for box %d.',k);
        end
    end
end
info=struct;
info.method='PWL cells and knees; nonnegative-range edge derivative reduced to degree at most two with full-degree fallback';
info.argmin=argmin;info.argmax=argmax;
info.boxCount=N;info.cellCount=counts(:,1);info.pieceCount=counts(:,2);
info.edgeCount=counts(:,3);info.stationaryCandidateCount=counts(:,4);
info.nearMultipleRootCount=counts(:,5);info.bisectionIterations=counts(:,6);
info.coordinateProjectionCount=counts(:,7);info.maxNormalizedRootResidual=counts(:,8);
info.reducedRootEdges=counts(:,9);info.derivativeSignExcludedEdges=counts(:,10);
info.fullDegreeFallbackEdges=counts(:,11);
info.rootWarnings=counts(:,5)>0 | counts(:,8)>256*eps;
info.rootWarningBoxCount=nnz(info.rootWarnings);
info.identityShortcut=sameRanges || (A.factor==0 && B.factor==0);
info.factorA=A.factor;info.factorB=B.factor;info.kneeMPa=Rk;
info.machineCertified=false;info.outwardRoundoffPadding=0;
info.realArithmeticCharacterization='Exact if geometric arithmetic and all real edge roots are exact.';
info.floatingPointQualification='Numerical extrema and feasible witnesses; not a guaranteed floating-point outer enclosure.';
info.rootCoordinateTolerance=8*eps;info.rootResidualDiagnosticTolerance=256*eps;
info.seconds=toc(tStart);
end
function C=prepareCurve(C,label)
if ~isstruct(C) || ~isfield(C,'x') || ~isfield(C,'y')
    error('sharp_box_bounds:curve','%s requires x and y.',label);
end
C.x=double(C.x(:));C.y=double(C.y(:));
if numel(C.x)<2 || numel(C.x)~=numel(C.y) || any(~isfinite([C.x;C.y])) ...
        || any(diff(C.x)<=0) || any(diff(C.y)<0)
    error('sharp_box_bounds:curve','%s must be finite continuous PWL with strictly increasing x and nondecreasing y.',label);
end
if ~isfield(C,'factor'),C.factor=1;end
validateattributes(C.factor,{'numeric'},{'scalar','real','finite','nonnegative'});
C.factor=double(C.factor);C.slope=diff(C.y)./diff(C.x);
end
function a=segmentSlope(C,x)
j=find(C.x<=x,1,'last');j=min(j,numel(C.slope));a=C.slope(j);
end
function r=rangeValue(C,u,v)
if u==v,r=0;return,end
sgn=1;if u>v,t=u;u=v;v=t;sgn=-1;end
j=find(C.x<=u,1,'last');j=min(j,numel(C.slope));
k=find(C.x<v,1,'last');k=min(k,numel(C.slope));
if j==k
    r=sgn*C.slope(j)*(v-u);
else
    r=C.slope(j)*(C.x(j+1)-u)+C.slope(k)*(v-C.x(k));
    if k>j+1,r=r+sum(diff(C.y(j+1:k)));end
    r=sgn*r;
end
end
function h=kernelDifference(A,B,uv,Rk)
zA=rangeValue(A,uv(1),uv(2))/Rk;zB=rangeValue(B,uv(1),uv(2))/Rk;
p=branch(zA,1);q=branch(zB,1);
if A.factor==0,h=-1e-7*B.factor*zB^q;return,end
if B.factor==0,h=1e-7*A.factor*zA^p;return,end
if p==q
    s=0;for j=0:p-1,s=s+zA^(p-1-j)*zB^j;end
    c=min(A.factor,B.factor);
    h=1e-7*((A.factor-c)*zA^p-(B.factor-c)*zB^p+c*(zA-zB)*s);
else
    h=1e-7*(A.factor*zA^p-B.factor*zB^q);
end
end
function p=branch(r,knee)
if r<knee,p=5;else,p=3;end
end
function val=affine(c,P)
val=c(1)+P(:,1)*c(2)+P(:,2)*c(3);
end
function pieces=splitPieces(pieces,c)
out={};
for j=1:numel(pieces)
    P=pieces{j};f=affine(c,P);
    if all(f<=0) || all(f>=0)
        out{end+1}=P;
    else
        Plo=clipPolygon(P,c);Phi=clipPolygon(P,-c);
        if ~isempty(Plo),out{end+1}=Plo;end
        if ~isempty(Phi),out{end+1}=Phi;end
    end
end
pieces=out;
end
function Q=clipPolygon(P,c)
if isempty(P),Q=P;return,end
f=affine(c,P);inside=f<=0;
if all(inside),Q=P;return,end
if ~any(inside),Q=zeros(0,2);return,end
n=size(P,1);
if n==1,Q=P(inside,:);return,end
if n==2
    t=f(1)/(f(1)-f(2));t=min(1,max(0,t));X=P(1,:)+t*(P(2,:)-P(1,:));
    if inside(1),Q=[P(1,:);X];else,Q=[X;P(2,:)];end
else
    Q=zeros(0,2);
    for j=1:n
        k=mod(j,n)+1;
        if inside(j),Q(end+1,:)=P(j,:);end
        if inside(j)~=inside(k)
            t=f(j)/(f(j)-f(k));t=min(1,max(0,t));
            Q(end+1,:)=P(j,:)+t*(P(k,:)-P(j,:));
        end
    end
end
if size(Q,1)>1
    Q=Q([true;any(diff(Q,1,1)~=0,2)],:);
    if size(Q,1)>1 && isequal(Q(1,:),Q(end,:)),Q(end,:)=[];end
end
end
function [uv,projected]=feasiblePoint(P,ua,du,va,dv,box)
uv=[ua+du*P(1),va+dv*P(2)];old=uv;
uv(1)=min(box(2),max(box(1),uv(1)));
uv(2)=min(box(4),max(box(3),uv(2)));
if uv(1)>uv(2)
    if uv(1)-uv(2)>128*eps(max([1 abs(uv)]))
        error('sharp_box_bounds:clipping','A clipped candidate violates u<=v beyond roundoff.');
    end
    lo=max(box(1),box(3));hi=min(box(2),box(4));
    if lo>hi,error('sharp_box_bounds:clipping','Cannot project an ordered candidate.');end
    z=min(hi,max(lo,mean(uv)));uv=[z z];
end
projected=~isequal(old,uv);
end
function [rr,dg,reduced,excluded,fallback]=edgeRoots(a,da,p,fa,b,db,q,fb)
dg=struct('nearMultiple',0,'bisections',0,'maxResidual',0);
rr=[];reduced=0;excluded=0;fallback=0;
alpha=fa*p*da;beta=fb*q*db;
if alpha==0 || beta==0 || sign(alpha)~=sign(beta)
    excluded=1;return
end
s=max(abs([alpha beta]));
if ~isfinite(s)
    c=derivativePolynomial(a,da,p,fa,b,db,q,fb);[rr,dg]=unitRoots(c);fallback=1;return
end
if p==q
    aa=(abs(alpha)/s)^(1/(p-1));bb=(abs(beta)/s)^(1/(q-1));
    left=[aa*a aa*da];right=[bb*b bb*db];
elseif p==5
    aa=sqrt(abs(alpha)/s);bb=sqrt(abs(beta)/s);
    left=aa*[a*a 2*a*da da*da];right=bb*[b db 0];
else
    aa=sqrt(abs(alpha)/s);bb=sqrt(abs(beta)/s);
    left=aa*[a da 0];right=bb*[b*b 2*b*db db*db];
end
c=left-right;
if aa==0 || bb==0 || max(abs(c))<=64*eps*max(abs([left right]))
    c=derivativePolynomial(a,da,p,fa,b,db,q,fb);[rr,dg]=unitRoots(c);fallback=1;return
end
[rr,dg]=unitRoots(c);reduced=1;
if ~isempty(rr)
    full=derivativePolynomial(a,da,p,fa,b,db,q,fb);fs=sum(abs(full));
    if fs>0
        residual=max(abs(polyval(fliplr(full),rr)))/fs;
        dg.maxResidual=max(dg.maxResidual,residual);
        if residual>256*eps
            [extra,old]=unitRoots(full);rr=unique([rr(:);extra(:)])';
            dg.nearMultiple=dg.nearMultiple+old.nearMultiple+1;
            dg.bisections=dg.bisections+old.bisections;
            dg.maxResidual=max(dg.maxResidual,old.maxResidual);fallback=1;
        end
    end
end
end
function c=derivativePolynomial(a,da,p,fa,b,db,q,fb)
c=zeros(1,max(p,q));
if p==3,pa=[1 2 1];else,pa=[1 4 6 4 1];end
if q==3,pb=[1 2 1];else,pb=[1 4 6 4 1];end
ja=0:p-1;jb=0:q-1;
c(1:p)=fa*p*da*pa.*a.^(p-1-ja).*da.^ja;
c(1:q)=c(1:q)-fb*q*db*pb.*b.^(q-1-jb).*db.^jb;
end
function [rr,dg]=unitRoots(c)
dg=struct('nearMultiple',0,'bisections',0,'maxResidual',0);
while numel(c)>1 && c(end)==0,c(end)=[];end
s=max(abs(c));rr=[];if s==0 || numel(c)==1,return,end
c=c/s;degree=numel(c)-1;
if degree==1
    r=-c(1)/c(2);
    if r>=-8*eps && r<=1+8*eps
        rr=min(1,max(0,r));dg.maxResidual=abs(polyval(fliplr(c),rr))/sum(abs(c));
    end
    return
end
[crit,dc]=unitRoots((1:degree).*c(2:end));
dg.bisections=dc.bisections;
dg.nearMultiple=dc.nearMultiple;
nodes=unique([0;crit(:);1]);v=polyval(fliplr(c),nodes);
resTol=256*eps*sum(abs(c));
for j=1:numel(nodes)
    if abs(v(j))<=resTol
        rr(end+1)=nodes(j);
        if nodes(j)>0 && nodes(j)<1,dg.nearMultiple=dg.nearMultiple+1;end
    end
end
for j=1:numel(nodes)-1
    if (v(j)<0 && v(j+1)>0) || (v(j)>0 && v(j+1)<0)
        lo=nodes(j);hi=nodes(j+1);fl=v(j);
        for it=1:100
            mid=(lo+hi)/2;fm=polyval(fliplr(c),mid);
            dg.bisections=dg.bisections+1;
            if fm==0,lo=mid;hi=mid;break,end
            if sign(fm)==sign(fl),lo=mid;fl=fm;else,hi=mid;end
            if hi-lo<=8*eps,break,end
        end
        rr(end+1)=(lo+hi)/2;
    end
end
rr=sort(rr);
if ~isempty(rr)
    rr=rr([true,diff(rr)>32*eps]);
    dg.maxResidual=max(abs(polyval(fliplr(c),rr)))/sum(abs(c));
end
end
