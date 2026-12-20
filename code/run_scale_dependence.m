function run_scale_dependence(runId)
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')))
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'results',runId);
assert(~isfolder(out),'Use a fresh run identifier.')
[p,q,z]=extrema([0.8;1.2],[1;1],[-5/3;-5/3]);
assert(abs(p+2/3)<1e-12 && abs(q+0.39168)<1e-12 && abs(z-1)<1e-12)
[p,q]=extrema([0.9;1.1],[2;2],[0;0]);
assert(abs(p-2*0.9^5)<1e-12 && abs(q-2*1.1^5)<1e-12)
[p,q]=extrema([0.8;1;1.2],[1;0;0],[0;1;1]);
assert(abs(p-0.8^5)<1e-12 && abs(q-1.2^3)<1e-12)
[p,q]=extrema([0.9;1.1],[0;0],[0;0]);assert(p==0 && q==0)
if strcmp(runId,'fixture'),disp('Analytical checks passed');return;end
S=load_study_inputs(root);w=S.cy(:,3);
cfg=jsondecode(fileread(fullfile(root,'extensions','scale_robustness','protocol.json')));
rk=90*0.2^(1/3);C=S.curves;f=cell(size(C));nom=zeros(size(C));
for i=1:numel(C)
 r=response_range(C(i),S.cy(:,1),S.cy(:,2));
 assert(all(r>=0) && all(w>=0))
 [k,ix]=sort(rk./r);v=w(ix);u=r(ix);
 f{i}=struct('k',k,'p5',[flipud(cumsum(flipud(v.*(u/rk).^5*1e-7)));0],...
 'p3',[0;cumsum(v.*(u/90).^3/2e6)]);
 nom(i)=sum(w.*fatigue_phi(r));assert(nom(i)>0)
end
rows=cell(30*numel(cfg.epsilon_grid),1);n=0;pair=0;
for i=1:numel(C)
 for j=1:numel(C)
  if C(i).hotspot~=C(j).hotspot || C(i).beta>=C(j).beta,continue,end
  pair=pair+1;
  for e=reshape(cfg.epsilon_grid,1,[])
   a=1-e;b=1+e;
   k=[f{i}.k;f{j}.k];t=unique([a;k(k>a&k<b);b]);
   [ai,bi,di]=terms(f{i},t);[aj,bj,dj]=terms(f{j},t);
   [lo,hi,cl,ch]=extrema(t,ai-aj,bi-bj);
   xl=di(1)-dj(end);xh=di(end)-dj(1);
   tol=1e-10*nom(j);
   assert(xl<=lo+tol && hi<=xh+tol && lo<=nom(i)-nom(j)+tol && hi>=nom(i)-nom(j)-tol)
   n=n+1;
   rows{n}=struct('pair_id',pair,'hotspot',char(C(i).hotspot),'beta_A',C(i).beta,'beta_B',C(j).beta,...
   'epsilon',e,'nominal_pct',100*(nom(i)-nom(j))/nom(j),'common_min_pct',100*lo/nom(j),'common_max_pct',100*hi/nom(j),...
   'scale_at_min',cl,'scale_at_max',ch,'common_resolved',lo>tol||hi<-tol,...
   'free_min_pct',100*xl/nom(j),'free_max_pct',100*xh/nom(j),'free_resolved',xl>tol||xh<-tol);
  end
 end
end
assert(n==240 && pair==30)
tbl=struct2table([rows{:}]);mkdir(out)
writetable(tbl,fullfile(out,'scale_dependence.csv'))
for e=reshape(cfg.epsilon_grid,1,[])
 k=tbl.epsilon==e;
 fprintf('epsilon %.6g common %d free %d\n',e,nnz(tbl.common_resolved(k)),nnz(tbl.free_resolved(k)))
end
end
function [a,b,d]=terms(f,t)
k=f.k;[breaks,idx]=unique(k,'last');
[~,bin]=histc(t,[-inf;breaks]);
ids=[0;idx];ix=1+ids(bin);
a=f.p5(ix);b=f.p3(ix);
d=t.^5.*a+t.^3.*b;
end
function [lo,hi,cl,ch]=extrema(t,a,b)
v=t.^5.*a+t.^3.*b;
i=find(a(1:end-1).*b(1:end-1)<0);
c=sqrt(-3*b(i)./(5*a(i)));
sel=c>t(i)&c<t(i+1);c=c(sel);i=i(sel);
v=[v;c.^5.*a(i)+c.^3.*b(i)];t=[t;c];
[lo,j]=min(v);cl=t(j);
[hi,j]=max(v);ch=t(j);
end
