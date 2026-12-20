function [q,rec,history]=future_rebuild(cy,curves,cfg)
t=tic;F=ones(size(cy,1),1+numel(curves));
for k=1:numel(curves),[~,F(:,k+1)]=damage_values(curves(k),cy);end
mass=sum(cy(:,3));mom=cy(:,3)'*F;scale=mom/mass;
assert(all(scale>0));V=F./scale;target=(mom/mass./scale)';
mx=max(abs(V),[],2);norms=mx.*sqrt(sum((V./mx).^2,2));V=V./norms;
prep=toc(t);solver=tic;selected=zeros(0,1);mask=false(size(cy,1),1);res=target;history=[];
opts=optimset('Display','off','TolX',cfg.nnls_tol_x,'MaxIter',cfg.nnls_max_iter);
for it=1:cfg.maximum_greedy_selections
 score=V*res;score(mask)=-Inf;[~,ix]=max(score);selected(end+1,1)=ix;mask(ix)=true;
 coef=lsqnonneg(V(selected,:)',target,opts);res=target-V(selected,:)'*coef;
 history(end+1,1)=max(abs(res));
 if history(end)<=cfg.fit_tolerance,break;end
end
pos=coef>0;ids=selected(pos);w=mass*coef(pos)./norms(ids);q=[cy(ids,1:2),w];solve=toc(solver);
rec=struct('basis_columns',size(F,2),'greedy_selections',it,'nodes',size(q,1),'positive_weights',all(w>0),'source_node_membership',all(ismember(q(:,1:2),cy(:,1:2),'rows')),'mass_relative_residual',abs(sum(w)/mass-1),'max_moment_relative_residual',max(abs(w'*F(ids,:)-mom)./mom),'preparation_seconds',prep,'solve_seconds',solve,'build_seconds_excluding_read',toc(t),'payload_bytes',numel(q)*8,'requires_original_rows',true,'scope','Moment matching for the mass and the 32 specified response functions, including controls.');
assert(rec.max_moment_relative_residual<=cfg.aggregate_tolerance && rec.mass_relative_residual<=cfg.aggregate_tolerance,'future:fit','Finite-suite positive rule did not meet the declared criterion.');
end
