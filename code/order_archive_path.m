function [inside,outside,info]=order_archive_path(H,L,G,e,n,dh,dl,scale)
assert(numel(dh)==n+1 && numel(dl)==n+1 && e>0 && e<1)
a=H;b=L;a.y=H.y*(1+e);b.y=L.y*(1+e);u=interval_bounds(a,b,G);
tol=max(u.padding,1e-10*scale);V=nan(n+1,n+1);
ncalls=0;nwarn=0;nnear=0;worst=0;witness=0;containment=0;
for i=[0 n/2 n]
 for j=[0 n/2 n]
  getvalue(i,j);
 end
end
outside=walk(tol);inside=walk(-tol);
assert(all(inside>=outside) && all(diff(inside)>=0) && all(diff(outside)>=0))
for i=1:n+1
 vals=V(i,isfinite(V(i,:)));assert(all(diff(vals)<=tol));
 vals=V(isfinite(V(:,i)),i);assert(all(diff(vals)>=-tol));
end
info=struct('queries',ncalls,'warn_boxes',nwarn,'near_nodes',nnear,'normalized_guard',tol/scale,...
 'max_root_residual',worst,'witness_discrepancy',witness,'inclusion_discrepancy',containment,...
 'min_corner',V(1,end),'max_corner',V(end,1),'center',V(1+n/2,1+n/2));
 function k=walk(t)
  k=zeros(n+1,1);
  if getvalue(0,n)>t,k(:)=n+1;return,end
  if getvalue(n,0)<=t,return,end
  lb=-1;ub=n;
  while ub-lb>1
   mid=floor((ub+lb)/2);
   if getvalue(mid,0)>t,ub=mid;else,lb=mid;end
  end
  ll=0;rr=n+1;
  while rr-ll>1
   mid=floor((ll+rr)/2);
   if getvalue(ub,mid)>t,ll=mid;else,rr=mid;end
  end
  k(ub+1)=rr;cur=rr;
  for row=ub+1:n
   while cur<=n && getvalue(row,cur)>t,cur=cur+1;end
   k(row+1)=cur;
   if cur==n+1,k(row+1:end)=n+1;break,end
  end
 end
 function v=getvalue(ii,jj)
  v=V(ii+1,jj+1);if isfinite(v),return,end
  aa=H;bb=L;aa.y=H.y*(1-e+(2*e*ii)/n);bb.y=L.y*(1-e+(2*e*jj)/n);
  [z,~,dg]=sharp_box_bounds(aa,bb,G);v=G(:,5)'*z;
  V(ii+1,jj+1)=v;ncalls=ncalls+1;
  nwarn=nwarn+dg.rootWarningBoxCount;worst=max(worst,max(dg.maxNormalizedRootResidual));
  nnear=nnear+(abs(v)<=tol);
  uv=dg.argmin;
  assert(all(uv(:,1)>=G(:,1) & uv(:,1)<=G(:,2) & uv(:,2)>=G(:,3) & uv(:,2)<=G(:,4) & uv(:,1)<=uv(:,2)))
  ra=response_range(aa,uv(:,1),uv(:,2));rb=response_range(bb,uv(:,1),uv(:,2));
  dv=G(:,5)'*abs(fatigue_phi(ra)-fatigue_phi(rb)-z);
  witness=max(witness,dv/scale);
  cv=v-(dh(ii+1)-dl(jj+1));
  containment=max(containment,cv/scale);
  assert(isfinite(v) && dv<=tol && cv<=tol)
 end
end
