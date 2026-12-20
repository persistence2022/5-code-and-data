function R=run_k2_rebuild(runId)
if nargin<1,error('k2:runId','Supply a fresh run identifier.');end
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')),'k2:runId','Invalid identifier.');
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);
assert(~isfolder(out)&&~isfile(out),'k2:exists','Preserve outputs; choose a fresh identifier.');
assert(strcmp(version('-release'),'2024b'),'k2:release','The verified target is MATLAB R2024b.');
assert(exist('lsqnonneg','file')==2,'k2:dependency','lsqnonneg is required.');
maxNumCompThreads(8);rng(20261013,'twister');
shape=jsondecode(fileread(fullfile(root,'data','original_cycles_shape.json')));
f=fopen(fullfile(root,'data','original_cycles.bin'),'rb','ieee-le');assert(f>=0);raw=fread(f,Inf,'*double');fclose(f);cy=reshape(raw,shape(2),shape(1))';
meta=jsondecode(fileread(fullfile(root,'data','source_metadata.json')));pre=meta.curves(meta.pre);
z=load(fullfile(root,'data','known_coefficients_rule.mat'),'q');supplied=z.q;
assert(isequal(size(cy),[181009 3])&&all(isfinite(cy),'all')&&all(cy(:,3)>0)&&all(cy(:,1)<=cy(:,2)));
assert(numel(pre)==12);mkdir(out);diary(fullfile(out,'diary.log'));cleanup=onCleanup(@()diary('off'));
started=tic;N=size(cy,1);a=zeros(N,10);b=a;crossing=false(N,1);rk=90*.2^(1/3);
segments=struct([]);pieces=struct([]);hotspots=unique(string({pre.hotspot}),'stable');s=0;kk=0;
for h=1:2
 ids=find(string({pre.hotspot})==hotspots(h));[ps,ix]=sort([pre(ids).preload]);ids=ids(ix);
 for seg=1:5
  s=s+1;c0=pre(ids(seg));c1=pre(ids(seg+1));a(:,s)=rangeOf(cy,c0);b(:,s)=rangeOf(cy,c1)-a(:,s);
  t=(rk-a(:,s))./b(:,s);cross=t>0&t<1&isfinite(t);crossing=crossing|cross;cuts=unique([0;t(cross);1]);
  segments(s).hotspot=hotspots(h);segments(s).c0=c0;segments(s).c1=c1;segments(s).beta0=ps(seg);segments(s).beta1=ps(seg+1);
  for j=1:numel(cuts)-1
   kk=kk+1;pieces(kk).segment=s;pieces(kk).alpha0=cuts(j);pieces(kk).alpha1=cuts(j+1);
  end
 end
end
rest=find(~crossing);fixed=find(crossing);F=ones(numel(rest),1);w=cy(rest,3);mass=sum(w);
for s=1:numel(segments)
 aa=a(rest,s);bb=b(rest,s);upper=aa+.5*bb>=rk;
 for k=0:5
  v=zeros(numel(rest),1);
  if k<=3,v(upper)=nchoosek(3,k)*aa(upper).^(3-k).*bb(upper).^k/(2e6*90^3);end
  v(~upper)=nchoosek(5,k)*aa(~upper).^(5-k).*bb(~upper).^k/(1e7*rk^5);
  F(:,end+1)=v;
 end
end
mom=w'*F;scale=(w'*abs(F))/mass;keep=scale>0;
V=F(:,keep)./scale(keep);target=(mom(keep)/mass./scale(keep))';
mx=max(abs(V),[],2);norms=mx.*sqrt(sum((V./mx).^2,2));V=V./norms;
preparationSeconds=toc(started);selected=zeros(0,1);mask=false(numel(rest),1);res=target;history=[];
nnOpts=optimset('Display','off','TolX',1e-14,'MaxIter',20000);solver=tic;
for it=1:min(600,numel(rest))
 score=V*res;score(mask)=-Inf;[~,idx]=max(score);selected(end+1,1)=idx;mask(idx)=true;
 coef=lsqnonneg(V(selected,:)',target,nnOpts);res=target-V(selected,:)'*coef;
 history(end+1)=max(abs(res));
 if history(end)<=1e-10/4,break;end
end
positive=coef>0;ids=selected(positive);weights=mass*coef(positive)./norms(ids);
q=[cy(fixed,:);cy(rest(ids),1:2),weights];solverSeconds=toc(solver);fullBuild=toc(started);
scaledCoefficientResidual=max(abs(weights'*F(ids,keep)-mom(keep))./(mass*scale(keep)));
massResidual=abs(sum(q(:,3))/sum(cy(:,3))-1);
coefficientDifference=weights'*F(ids,:)-mom;coefficientBounds=zeros(numel(segments),1);
for s=1:numel(segments)
 lower=sum(cy(:,3).*sn(min(a(:,s),a(:,s)+b(:,s))));
 coefficientBounds(s)=sum(abs(coefficientDifference(2+(s-1)*6:1+s*6)))/lower;
end
save(fullfile(out,'rebuilt_rule.mat'),'q','fixed','rest','ids','weights','history','scaledCoefficientResidual','massResidual','-v7');
save(fullfile(out,'coefficient_audit.mat'),'mom','scale','keep','target','coefficientDifference','coefficientBounds','-v7');
resp=cell(12,1);direct=zeros(12,1);rebuilt=direct;given=direct;
for k=1:12
 direct(k)=sum(cy(:,3).*sn(rangeOf(cy,pre(k))));rebuilt(k)=sum(q(:,3).*sn(rangeOf(q,pre(k))));given(k)=sum(supplied(:,3).*sn(rangeOf(supplied,pre(k))));
 resp{k}=struct('hotspot',string(pre(k).hotspot),'beta',pre(k).preload,'direct',direct(k),'rebuilt',rebuilt(k),'supplied',given(k),'rebuilt_relative_error',abs(rebuilt(k)-direct(k))/direct(k),'supplied_relative_error',abs(given(k)-direct(k))/direct(k));
end
T=struct2table([resp{:}]);writetable(T,fullfile(out,'response_checks.csv'));pair={};n=0;
for h=hotspots
 ix=find(string({pre.hotspot})==h);[~,order]=sort([pre(ix).preload]);ix=ix(order);
 for i=1:5
  for j=i+1:6
   A=ix(i);B=ix(j);n=n+1;pair{n}=struct('hotspot',h,'beta_A',pre(A).preload,'beta_B',pre(B).preload, ...
    'direct',direct(A)-direct(B),'rebuilt',rebuilt(A)-rebuilt(B),'supplied',given(A)-given(B), ...
    'rebuilt_error_over_DB',abs((rebuilt(A)-rebuilt(B))-(direct(A)-direct(B)))/direct(B), ...
    'rebuilt_supplied_error_over_DB',abs((rebuilt(A)-rebuilt(B))-(given(A)-given(B)))/direct(B));
  end
 end
end
P=struct2table([pair{:}]);writetable(P,fullfile(out,'pair_checks.csv'));
nodes=(-cos((0:5)'*pi/5)+1)/2;point={};n=0;
for j=1:numel(pieces)
 pp=pieces(j);s=pp.segment;ar=rangeOf(q,segments(s).c0);br=rangeOf(q,segments(s).c1)-ar;
 for k=1:6
  alpha=pp.alpha0+(pp.alpha1-pp.alpha0)*nodes(k);d=sum(cy(:,3).*sn(a(:,s)+alpha*b(:,s)));dr=sum(q(:,3).*sn(ar+alpha*br));n=n+1;
  point{n}=struct('piece',j,'segment',s,'alpha',alpha,'direct',d,'rebuilt',dr,'relative_error',abs(dr-d)/d);
 end
end
PC=struct2table([point{:}]);writetable(PC,fullfile(out,'piece_node_checks.csv'));
checks=struct('positive_weights',all(q(:,3)>0),'ordered_endpoints',all(q(:,1)<=q(:,2)), ...
 'source_node_membership',all(ismember(q(:,1:2),cy(:,1:2),'rows')), ...
 'coefficient_residual',scaledCoefficientResidual<=1e-10,'mass_residual',massResidual<=1e-10, ...
 'response_values',all(T.rebuilt_relative_error<=1e-10),'pair_values',all(P.rebuilt_error_over_DB<=1e-10), ...
 'supplied_pair_equivalence',all(P.rebuilt_supplied_error_over_DB<=1e-10),'piece_nodes',all(PC.relative_error<=1e-10));
passed=all(structfun(@(x)x,checks));
R=struct('passed',passed,'checks',checks,'runtime',version,'architecture',computer,'threads',maxNumCompThreads,'seed',20261013, ...
 'lsqnonneg_path',which('lsqnonneg'),'optimization_toolbox_installed',~isempty(ver('optim')), ...
 'rows',size(cy,1),'curves',numel(pre),'segments',numel(segments),'pieces',numel(pieces),'basis_columns',size(F,2), ...
 'retained_crossing_rows',numel(fixed),'fitted_positive_rows',numel(ids),'total_nodes',size(q,1),'greedy_iterations',it, ...
 'scaled_coefficient_residual',scaledCoefficientResidual,'mass_relative_residual',massResidual, ...
 'max_coefficient_bound',max(coefficientBounds),'max_response_relative_error',max(T.rebuilt_relative_error), ...
 'max_pair_error_over_DB',max(P.rebuilt_error_over_DB),'max_pair_difference_from_supplied_over_DB',max(P.rebuilt_supplied_error_over_DB), ...
 'piece_node_checks',height(PC),'max_piece_node_relative_error',max(PC.relative_error), ...
 'q_exact_array_equal_to_supplied',isequal(q,supplied),'preparation_seconds',preparationSeconds,'solver_seconds',solverSeconds,'build_seconds',fullBuild, ...
 'performance_scope','Reconstruction elapsed times only; not a controlled performance experiment and not substituted into published timing tables.', ...
 'comparison_scope','61 polynomial basis columns, 12 responses, 30 paired contrasts and 276 checks on 46 polynomial pieces.', ...
 'completed',char(datetime('now','TimeZone','local','Format','yyyy-MM-dd''T''HH:mm:ssXXX')));
writejson(fullfile(out,'summary.json'),R);disp(R);assert(passed,'k2:verification','Reconstruction failed its declared checks.');
end
function r=rangeOf(cy,c)
x=c.x(:);y=c.y(:)*sign(c.y(end)-c.y(1))*c.stressFactor;r=interp1(x,y,cy(:,2))-interp1(x,y,cy(:,1));assert(all(r>=0));
end
function d=sn(r)
rk=90*.2^(1/3);d=(r/90).^3/2e6;low=r<rk;d(low)=(r(low)/rk).^5/1e7;
end
function writejson(file,value)
f=fopen(file,'w','n','UTF-8');assert(f>0);fprintf(f,'%s',jsonencode(value,PrettyPrint=true));fclose(f);
end
