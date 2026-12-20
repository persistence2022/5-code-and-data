function run_weight_assignment(runId,mode)
if nargin<2,mode='full';end
assert(~isempty(regexp(runId,'^[a-zA-Z0-9_-]+$','once')) && any(strcmp(mode,{'full','smoke'})))
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results',runId);
assert(~isfolder(out) && ~isfile(out))
toy=[-2 5 0;0 -2 2];w0=[3 2 4;1 2 2];
[ll,hh]=envelope(toy,w0);
for j=1:2
 allval=perms(w0(j,:))*toy(j,:)';
 assert(ll(j)==min(allval) && hh(j)==max(allval))
end
S=load_study_inputs(root);maps=S.curves;
t=readtable(fullfile(root,'data','derived_provenance','case_weight_alignment.csv'),'Encoding','UTF-8','TextType','string');
assert(height(t)==342 && numel(unique(t.data_hash))==342)
fp=fopen(fullfile(root,'height_sensitivity','inputs','cycles115.bin'),'r','ieee-le');assert(fp>=0)
cleanup=onCleanup(@()fclose(fp));cy=fread(fp,[4,Inf],'double')';ids=cy(:,4);
assert(isequal(cy(:,1:2),S.cy(:,1:2)) && all(cy(:,3)==.5|cy(:,3)==1))
assert(isequal(unique(ids),(1:342)'))
g=findgroups(t.DLC,t.yaw_deg,t.wind_speed_mps,t.record_duration_s);
assert(max(g)==62)
ind=cell2mat(arrayfun(@(j)padidx(find(g==j)),(1:max(g))','UniformOutput',false));
v=[t.weight_total t.weight_original t.weight_xlsx_original];assert(all(v>0,'all'))
vv=v./sum(v,1);tmp=[vv;0 0 0];u=tmp(:,1);w=tmp(:,2);h=tmp(:,3);
assert(all(abs(sort(w(ind),2)-sort(h(ind),2))<1e-14,'all'))
assert(max(abs(cy(:,3).*vv(ids,1)-S.cy(:,3)))<1e-13)
grp=sum(u(ind),2);wt=grp.*w(ind)./sum(w(ind),2);
sel=ind<=342;z=w(ind);assert(max(abs(wt(sel)./z(sel)-1))<1e-7)
assert(max(abs(u(ind(sel))-grp(g(ind(sel)))./sum(sel(g(ind(sel)),:),2)))<1e-14)
assert(sum(t.weight_original~=t.weight_xlsx_original)==93)
ns=numel(maps);terms=cell(ns,1);
for j=1:ns
 r=response_range(maps(j),cy(:,1),cy(:,2));
 u1=cy(:,3).*fatigue_phi(r);
 dk=accumarray(ids,u1,[342 1]);d=damage_values(maps(j),S.cy);
 assert(abs(vv(:,1)'*dk-d)<=1e-10*d)
 keep=r>0;mass=cy(keep,3);tc=ids(keep);y=r(keep)/(90*.2^(1/3));
 power5=y*1.001<=1;power3=y*.999>=1;cross=~(power5|power3);
 terms{j}=struct('c5',accumarray(tc(power5),mass(power5).*y(power5).^5,[342 1]),...
  'c3',accumarray(tc(power3),mass(power3).*y(power3).^3,[342 1]),...
  'id',tc(cross),'w',mass(cross),'r',y(cross));
 for c=[.999 .9995 1 1.0005 1.001]
  cmp=accumarray(ids,cy(:,3).*fatigue_phi(r*c),[342 1]);
  assert(max(abs(at(terms{j},c)-cmp)./max(cmp,realmin))<1e-10)
 end
end
R={};A={};pid=0;
for i=1:ns
 for j=1:ns
  if maps(i).hotspot~=maps(j).hotspot || maps(i).beta>=maps(j).beta,continue,end
  pid=pid+1;
  id=struct('pair_id',pid,'hotspot',char(maps(i).hotspot),'beta_A',maps(i).beta,'beta_B',maps(j).beta);
  if strcmp(mode,'smoke') && ~ismember(pid,[11 26]),continue,end
  a=terms{i};b=terms{j};dm=vv'*[at(a,1),at(b,1)];scale=sum(dm(1,:));
  for tau=[-.005 0 .005]
   for e=[0 .0005 .001]
    [l,h,lw,hw]=bounds(a,b,e,1+tau,ind,wt,vv);
    assert(all(lw<=hw+1e-10*scale) && l<=lw(1)+1e-10*scale && h>=hw(1)-1e-10*scale)
    row=id;row.threshold_pct=100*tau;row.epsilon=e;row.reference=dm(1,2);
    row.lower=l;row.upper=h;row.primary_lower=lw(1);row.primary_upper=hw(1);
    row.text_lower=lw(2);row.text_upper=hw(2);row.sheet_lower=lw(3);row.sheet_upper=hw(3);
    row.primary_change_pct=100*(dm(1,1)/dm(1,2)-1);
    row.text_change_pct=100*(dm(2,1)/dm(2,2)-1);row.sheet_change_pct=100*(dm(3,1)/dm(3,2)-1);
    row.sign_permutation=cert(l,h,scale);row.sign_primary=cert(lw(1),hw(1),scale);
    row.sign_text=cert(lw(2),hw(2),scale);row.sign_sheet=cert(lw(3),hw(3),scale);
    assert(row.sign_permutation==0 || row.sign_permutation==row.sign_primary)
    R{end+1}=row;
   end
  end
  s=sign(dm(1,1)-dm(1,2));assert(s~=0)
  lo=0;hi=.001;state='crossing';
  if worst(a,b,lo,s,ind,wt,vv)<=0
   hi=0;state='lost_at_zero';
  elseif worst(a,b,hi,s,ind,wt,vv)>0
   lo=hi;state='above_grid';
  else
   while hi-lo>1e-11
    md=(lo+hi)/2;
    if worst(a,b,md,s,ind,wt,vv)>0,lo=md;else,hi=md;end
   end
  end
  u=id;u.sign=s;u.status=state;u.amplitude_lo=lo;u.amplitude_hi=hi;
  u.oriented_at_lo=worst(a,b,lo,s,ind,wt,vv);u.oriented_at_hi=worst(a,b,hi,s,ind,wt,vv);
  A{end+1}=u;
 end
end
assert(pid==30)
r=struct2table([R{:}]);p=struct2table([A{:}]);disp(groupsummary(r,{'epsilon','threshold_pct'},'sum',{'sign_permutation','sign_primary'}))
if strcmp(mode,'smoke'),assert(height(r)==18 && height(p)==2);return,end
assert(height(r)==270 && height(p)==30)
mkdir(out)
writetable(r,fullfile(out,'weight_bounds.csv'));writetable(p,fullfile(out,'weight_margins.csv'));
end
function x=padidx(a)
assert(ismember(numel(a),[1,6]))
x=[a(:)' 343*ones(1,6-numel(a))];
end
function v=at(f,s)
v=1e-7*(s^5*f.c5+s^3*f.c3);
if ~isempty(f.id)
 y=s*f.r;
 v=v+1e-7*accumarray(f.id,f.w.*min(y.^3,y.^5),[342 1]);
end
end
function [lo,hi]=envelope(v,w)
w=sort(w,2);v=sort(v,2);
lo=sum(v.*fliplr(w),2);hi=sum(v.*w,2);
end
function [l,h,lw,hw]=bounds(a,b,e,k,ind,wt,vv)
lo=at(a,1-e)-k*at(b,1+e);hi=at(a,1+e)-k*at(b,1-e);
lw=vv'*lo;hw=vv'*hi;
lo(343)=0;hi(343)=0;
[lg,~]=envelope(lo(ind),wt);[~,hg]=envelope(hi(ind),wt);
single=ind(:,2)==343;
lg(single)=lo(ind(single,1)).*wt(single,1);hg(single)=hi(ind(single,1)).*wt(single,1);
l=sum(lg);h=sum(hg);
end
function r=worst(a,b,e,s,ind,wt,vv)
[l,h]=bounds(a,b,e,1,ind,wt,vv);
if s>0,r=l;else,r=-h;end
end
function z=cert(l,h,s)
z=double(l>1e-10*s)-double(h< -1e-10*s);
end
