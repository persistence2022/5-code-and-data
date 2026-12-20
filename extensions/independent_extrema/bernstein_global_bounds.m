function R=bernstein_global_bounds(A,B,G,opt)
timer=tic; [T,An,Bn,g,tr,md]=independent_mesh(A,B,G);
S=independent_value(A,zero(B),[G(1) G(4)])-independent_value(zero(A),B,[G(1) G(4)]);
if S==0,S=1;end
fa=A.factor*1e-7/S;fb=B.factor*1e-7/S;pad=opt.roundoffAllowance;
n=size(T,1); lb=zeros(n,1);ub=lb; bestlo=inf;besthi=-inf;wlo=[nan nan];whi=wlo;
for k=1:n
 [lb(k),ub(k),vals,W]=node(T(k,:),fa,fb,pad);
 [bestlo,besthi,wlo,whi]=incumbent(vals,W,bestlo,besthi,wlo,whi);
end
splits=0; history=zeros(0,7); status='';nextHistory=1;
while true
 low=min([lb;bestlo]); high=max([ub;besthi]); gaps=[bestlo-low high-besthi];
 if splits==0||splits>=nextHistory
  history(end+1,:)=[splits,toc(timer),low,bestlo,besthi,high,size(T,1)];
  nextHistory=max(splits+1,2*nextHistory);
 end
 if max(gaps)<=opt.tolerance,status='converged';break,end
 if splits>=opt.maxSplits,status='node_limit';break,end
 if toc(timer)>=opt.maxSeconds,status='time_limit';break,end
 score=max(bestlo-lb,ub-besthi);[~,k]=max(score);row=T(k,:);
 V=reshape(row(1:6),2,3)';edges=[1 2;2 3;3 1];len=sum((V(edges(:,1),:)-V(edges(:,2),:)).^2,2);
 [~,e]=max(len); i=edges(e,1);j=edges(e,2);m=(V(i,:)+V(j,:))/2;
 if isequal(m,V(i,:))||isequal(m,V(j,:)),status='geometry_stagnation';break,end
 left=row;right=row; VL=V;VR=V;VL(j,:)=m;VR(i,:)=m;
 left(1:6)=reshape(VL',1,6);right(1:6)=reshape(VR',1,6);
 for offset=[6 9]
  r=(row(offset+i)+row(offset+j))/2;left(offset+j)=r;right(offset+i)=r;
 end
 T(k,:)=left;T(end+1,:)=right;
 for idx=[k size(T,1)]
  [lb(idx,1),ub(idx,1),vals,W]=node(T(idx,:),fa,fb,pad);
  [bestlo,besthi,wlo,whi]=incumbent(vals,W,bestlo,besthi,wlo,whi);
 end
 splits=splits+1;
 keep=lb<bestlo|ub>besthi;T=T(keep,:);lb=lb(keep);ub=ub(keep);
end
history(end+1,:)=[splits,toc(timer),low,bestlo,besthi,high,size(T,1)];
R=struct('status',status,'scale',S,'min_lower',low*S,'min_upper',bestlo*S, ...
 'max_lower',besthi*S,'max_upper',high*S,'min_gap',gaps(1),'max_gap',gaps(2), ...
 'argmin',tr(1)+tr(2)*wlo,'argmax',tr(1)+tr(2)*whi,'splits',splits, ...
 'active_nodes',size(T,1),'seconds',toc(timer),'mesh',md,'history',history, ...
 'machineCertified',false,'roundoffAllowance',pad);
end
function C=zero(C),C.factor=0;end
function [lo,hi,vals,W]=node(t,a,b,pad)
c=bernstein_coefficients(t(7:9),t(13),a,t(10:12),t(14),b);
lo=min(c)-pad;hi=max(c)+pad;
ra=[t(7:9) mean(t(7:9))];rb=[t(10:12) mean(t(10:12))];
vals=a*ra.^t(13)-b*rb.^t(14);V=reshape(t(1:6),2,3)';W=[V;mean(V,1)];
end
function [l,h,wl,wh]=incumbent(v,W,l,h,wl,wh)
[a,i]=min(v);if a<l,l=a;wl=W(i,:);end
[a,i]=max(v);if a>h,h=a;wh=W(i,:);end
end
