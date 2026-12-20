function run_order_probability(runId,mode,referenceId)
if nargin<2,mode='full';end
if nargin<3,referenceId='preload_analysis';end
assert(any(strcmp(mode,{'full','smoke','fixture','records'})))
assert(~isempty(regexp(runId,'^[a-zA-Z0-9_-]+$','once')) && ~isempty(regexp(referenceId,'^[a-zA-Z0-9_-]+$','once')))
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'results',runId);
assert(~isfolder(out),'Choose an unused run identifier.')
testcuts();
if strcmp(mode,'fixture'),return,end
n=262144;m=1024;
if strcmp(mode,'smoke'),n=4096;m=16;end
src=fullfile(root,'results',referenceId);
sig=study_signature(root);
if ~strcmp(mode,'records')
 sig0=jsondecode(fileread(fullfile(src,'signature.json')));
 assert(strcmp(sig0.sha256,sig.sha256),'Archive inputs do not match the study.')
end
S=load_study_inputs(root);C=S.curves;w=S.cy(:,3);
assert(numel(C)==12 && all(w>=0))
rk=90*0.2^(1/3);nom=zeros(1,12);terms=cell(1,12);
for i=1:12
 r=response_range(C(i),S.cy(:,1),S.cy(:,2));
 [z,ix]=sort(rk./r);u=r(ix);v=w(ix);
 [knots,idx]=unique(z,'last');
 f=struct('k',[-inf;knots],'idx',[0;idx]+1,...
  'p5',[flipud(cumsum(flipud(v.*(u/rk).^5*1e-7)));0],...
  'p3',[0;cumsum(v.*(u/90).^3/2e6)]);
 nom(i)=sum(w.*fatigue_phi(r));terms{i}=f;
 for s=[.999 .9995 1 1.0005 1.001]
  assert(abs(evaluate(f,s)-sum(w.*fatigue_phi(r*s)))<=1e-10*nom(i))
 end
end
mkdir(out)
allrows={};diagrows={};paths={};maxwidth=[0 0];
for e=[.0005 .001]
 d=zeros(n+1,12);
 for i=1:12
  d(:,i)=evaluate(terms{i},1-e+(2*e/n)*(0:n)');
  assert(all(diff(d(:,i))>0))
 end
 pair=0;
 for i=1:12
  for j=1:12
   if C(i).hotspot~=C(j).hotspot || C(i).beta>=C(j).beta,continue,end
   pair=pair+1;
   h=i;l=j;
   if nom(i)<nom(j),h=j;l=i;end
   normD=nom(h)+nom(l);tol=1e-10*normD;
   assert(nom(h)-nom(l)>tol)
   id=struct('pair_id',pair,'hotspot',char(C(i).hotspot),'beta_A',C(i).beta,'beta_B',C(j).beta,...
     'beta_high',C(h).beta,'beta_low',C(l).beta,'epsilon',e,'builder','record','cells',0);
   inside=discretize(d(:,h)+tol,[-inf;d(:,l);inf])-1;
   outside=discretize(d(:,h)-tol,[-inf;d(:,l);inf],'IncludedEdge','right')-1;
   append_pair(id,inside,outside,1);
   if C(i).beta~=.5 || C(j).beta~=1 || strcmp(mode,'records'),continue,end
   for method={'geometry','decision'}
    for budget=[128 2048]
     id.builder=method{1};id.cells=budget;
     b=load(fullfile(src,sprintf('archive_%s_%d.mat',id.builder,budget)),'G');
     assert(size(b.G,1)==budget && abs(sum(b.G(:,5))/S.mass-1)<1e-12)
     [ki,ko,dd]=order_archive_path(C(h),C(l),b.G,e,m,d(1:n/m:end,h),d(1:n/m:end,l),normD);
     append_pair(id,ki,ko,2);
     rec=id;fields=fieldnames(dd);
     for jx=1:numel(fields),rec.(fields{jx})=dd.(fields{jx});end
     diagrows{end+1}=rec;
     z=repmat(id,m+1,1);pt=struct2table(z);pt.column=(0:m)';pt.inner_cut=ki;pt.outer_cut=ko;paths{end+1}=pt;
     fprintf('%s h=%s e=%g J=%d evaluations=%d\n',id.builder,id.hotspot,e,budget,dd.queries)
    end
   end
  end
 end
 assert(pair==30)
end
assert(numel(allrows)==120+2*numel(diagrows))
if strcmp(mode,'full')
 assert(all(maxwidth<=[2e-5 .004]) && numel(diagrows)==16)
end
writetable(struct2table([allrows{:}]),fullfile(out,'order_probability.csv'));
if ~isempty(diagrows)
 writetable(struct2table([diagrows{:}]),fullfile(out,'frontier_extrema.csv'));
 writetable(vertcat(paths{:}),fullfile(out,'order_frontiers.csv'));
end
fprintf('Rows %d, maximum bracket widths %.10g %.10g\n',numel(allrows),maxwidth)
 function append_pair(case_id,a,b,whichset)
  nn=numel(a)-1;
  for law={'uniform','triangular'}
   [low,high]=order_strip_bounds(a,b,law{1});
   foot=2*ceil(a(1:2:end)/2);foot=min(nn+2,foot);
   back=2*ceil(b(1:2:end)/2);back=min(nn+2,back);
   [cl,ch]=order_strip_bounds(foot/2,back/2,law{1});
   assert(all(low>=cl-1e-13 & high<=ch+1e-13))
   line=case_id;line.law=law{1};line.intervals=nn;
   line.product_lower=low(1);line.product_upper=high(1);line.supremum_lower=low(2);line.supremum_upper=high(2);
   line.coarse_product_lower=cl(1);line.coarse_product_upper=ch(1);
   line.coarse_supremum_lower=cl(2);line.coarse_supremum_upper=ch(2);
   allrows{end+1}=line;
   maxwidth(whichset)=max([maxwidth(whichset) high-low]);
  end
 end
end
function d=evaluate(f,t)
[~,bin]=histc(t,f.k);i=f.idx(bin);
d=t.^5.*f.p5(i)+t.^3.*f.p3(i);
end
function testcuts()
n=64;g=(0:n)';
for law={'triangular','uniform'}
 for u=[0 n+1]
  [lo,hi]=order_strip_bounds(u*ones(n+1,1),u*ones(n+1,1),law{1});
  assert(isequal(lo,hi) && all(lo==(u==0)))
 end
 [lo,hi]=order_strip_bounds(g,g,law{1});assert(all(lo<=[.5 1] & hi>=[.5 1]))
end
for h=[-16 0 12 32]
 k=min(n+1,max(0,g+h));[lo,hi]=order_strip_bounds(k,k,'uniform');
 p=.5*(1-abs(h/n))^2;if h<0,p=1-p;end
 z=[p min(1,1-h/n)];assert(all(lo<=z & hi>=z))
end
k=[0;1;3;3;6;6;7];[lo,hi]=order_strip_bounds(k,k,'uniform');A=perms(0:5);
for inner=[0 1]
 if inner,bb=min(6,k(2:end));r=lo;else,bb=max(0,k(1:end-1)-1);r=hi;end
 scores=mean(A>=bb',2);
 assert(max(abs([mean(scores) max(scores)]-r))<1e-13)
end
end
