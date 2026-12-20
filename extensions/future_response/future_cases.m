function C=future_cases(D,cfg)
C=struct([]);n=0;
for h=1:numel(cfg.hotspots)
 B=D.curves([D.curves.hotspot]==string(cfg.hotspots{h}) & [D.curves.beta]==cfg.reference_beta);
 assert(isscalar(B));R=B.x(end)-B.x(1);span=B.y(end)-B.y(1);
 for s=1:numel(cfg.scenario_names)
  n=n+1;A=B;delta=cfg.shift_delta(s);kap=cfg.stiffness_kappa(s);
  t=(B.x-B.x(1))/R;A.x=B.x+delta*R*sin(pi*t);A.x([1 end])=B.x([1 end]);
  if kap~=1
   xx=unique([A.x;B.x(1)+R*cfg.local_stiffness_interval(:)]);
   yy=interp1(A.x,A.y,xx);sl=diff(yy)./diff(xx);mid=(xx(1:end-1)+xx(2:end))/2;
   inside=mid>B.x(1)+R*cfg.local_stiffness_interval(1) & mid<B.x(1)+R*cfg.local_stiffness_interval(2);
   sl(inside)=sl(inside)*kap;A.x=xx;A.y=[yy(1);yy(1)+cumsum(sl.*diff(xx))];
  end
  A.y=A.y+cfg.offset_fraction_of_stress_span(s)*span;A.name=string(cfg.scenario_names{s});
  assert(all(diff(A.x)>0) && all(diff(A.y)>=0));assert(isequal(A.x([1 end]),B.x([1 end])));
  family=D.curves([D.curves.hotspot]==B.hotspot);[~,ord]=sort([family.beta]);family=family(ord);
  grid=unique([vertcat(family.x);A.x]);ya=interp1(A.x,A.y,grid);ya=ya-ya(1);best=Inf;bestalpha=NaN;bestbeta=NaN;
  for j=1:numel(family)-1
   f0=interp1(family(j).x,family(j).y,grid);f0=f0-f0(1);
   f1=interp1(family(j+1).x,family(j+1).y,grid);f1=f1-f1(1);v=f1-f0;
   alpha=max(0,min(1,(v'*(ya-f0))/max(v'*v,realmin)));
   err=max(abs(ya-f0-alpha*v))/span;
   if err<best,best=err;bestalpha=alpha;bestbeta=family(j).beta;end
  end
  old=unique(vertcat(family.x));sl=diff(A.y)./diff(A.x);jump=abs(diff(sl))*R/span;
  distance=min(abs(A.x(2:end-1)-old'),[],2);off=distance>1e-12*R;
  if any(off),[maxjump,ix]=max(jump.*off);knot=A.x(ix+1);else,maxjump=0;knot=NaN;end
  control=s<=2;outfamily=best>1e-10 && maxjump>1e-10;
  assert(control || outfamily,'future:family','New response needs an actual out-of-family witness.');
  C=future_append(C,struct('id',sprintf('h%d_%s',h,cfg.scenario_names{s}),'hotspot',B.hotspot,'scenario',string(cfg.scenario_names{s}),'delta',delta,'kappa',kap,'offset_fraction',cfg.offset_fraction_of_stress_span(s),'is_control',control,'A',A,'B',B,'family_residual',best,'nearest_segment_beta0',bestbeta,'nearest_alpha',bestalpha,'offgrid_relative_slope_jump',maxjump,'offgrid_knot',knot,'out_of_family',outfamily));
 end
end
end
