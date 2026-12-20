function [G,details]=build_archive(cy,budget,method,training)
started=tic;N=size(cy,1);assert(all(cy(:,3)>0) && all(cy(:,1)<=cy(:,2)));
domain=[min(cy(:,1)),max(cy(:,1)),min(cy(:,2)),max(cy(:,2))];
F=[];
if strcmp(method,'decision')
 for k=1:numel(training)
  [~,f]=damage_values(training(k).A,cy);[db,b]=damage_values(training(k).B,cy);
  F(:,k)=(f-b)/max(db,realmin);
 end
end
cells=cell(budget,1);boxes=zeros(budget,4);loss=zeros(budget,1);
cells{1}=(1:N)';boxes(1,:)=domain;loss(1)=score(cells{1});n=1;
while n<budget
 [best,j]=max(loss(1:n));if ~isfinite(best) || best<=0,break;end
 ids=cells{j};span=max(cy(ids,1:2),[],1)-min(cy(ids,1:2),[],1);
 normspan=span./max([domain(2)-domain(1),domain(4)-domain(3)],realmin);
 [~,dim]=max(normspan);[v,order]=sort(cy(ids,dim));w=cy(ids(order),3);cum=cumsum(w);i=find(cum>=cum(end)/2,1);
 allowed=find(diff(v)>0);if isempty(allowed),loss(j)=-Inf;continue;end
 [~,ii]=min(abs(allowed-i));cutidx=allowed(ii);cut=v(cutidx)+(v(cutidx+1)-v(cutidx))/2;
 left=ids(order(1:cutidx));right=ids(order(cutidx+1:end));old=boxes(j,:);
 cells{j}=left;cells{n+1}=right;boxes(n+1,:)=old;
 if dim==1,boxes(j,2)=cut;boxes(n+1,1)=cut;else,boxes(j,4)=cut;boxes(n+1,3)=cut;end
 loss(j)=score(left);loss(n+1)=score(right);n=n+1;
end
G=zeros(n,7);membership=zeros(N,1,'uint32');maxViolation=0;
for j=1:n
 b=boxes(j,:);ids=cells{j};u=(b(1)+b(2))/2;v=(b(3)+b(4))/2;
 if u>v,t=min(max((u+v)/2,max(b(1),b(3))),min(b(2),b(4)));u=t;v=t;end
 assert(u>=b(1) && u<=b(2) && v>=b(3) && v<=b(4));
 G(j,:)=[b,sum(cy(ids,3)),u,v];membership(ids)=j;
 maxViolation=max(maxViolation,max([b(1)-cy(ids,1);cy(ids,1)-b(2);b(3)-cy(ids,2);cy(ids,2)-b(4)],[],'all'));
end
details=struct('method',method,'requested_boxes',budget,'actual_boxes',n,'build_seconds',toc(started),'mass_relative_error',abs(sum(G(:,5))/sum(cy(:,3))-1),'maximum_membership_violation',maxViolation,'all_assigned',all(membership>0),'original_cycle_rows',N,'payload_bytes',numel(G)*8,'minimal_mass_support_bytes',n*5*8,'schema','[ulo,uhi,vlo,vhi,mass,geometryCentreU,geometryCentreV]; centres redundant, no centroid/count/support-index constraints','information_class','labelled nonnegative submeasures of given mass supported in each closed cell; not all data-dependent construction constraints');
assert(details.mass_relative_error<1e-12 && maxViolation<=0 && details.all_assigned);
 function s=score(ids)
  if numel(ids)<2,s=-Inf;return;end
  if strcmp(method,'decision'),spread=max(max(F(ids,:),[],1)-min(F(ids,:),[],1));
  else,span2=max(cy(ids,1:2),[],1)-min(cy(ids,1:2),[],1);spread=max(span2./max([domain(2)-domain(1),domain(4)-domain(3)],realmin));end
  s=sum(cy(ids,3))*spread;
 end
end
