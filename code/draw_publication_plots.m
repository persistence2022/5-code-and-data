function draw_publication_plots(out,selection,mode)
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<2 || isempty(selection),selection=[2:12 101:108 110];end
if nargin<3,mode='all';end
assert(ismember(string(mode),["all","proof"]))
assert(isempty(setdiff(selection,[2:12 101:108 110])) && ~isfolder(out) && ~isfile(out))
assert(ispc && ismember("Times New Roman",string(listfonts)))
mkdir(out)
names=["","Fig02_exact_counterexamples","Fig03_decision_budget","Fig04_original_archive", ...
 "Fig05_cost_and_known_family","Fig06_external_response_transfer","Fig07_ideal_joint_control", ...
 "Fig08_direct_threshold_decisions","Fig09_load_interval_attribution", ...
 "Fig10_preload_competition_family","Fig11_interval_contribution_maps","Fig12_order_loss", ...
 "FigS01_numerical_validation","FigS02_conditional_interpretation","FigS03_solver_optimization", ...
 "FigS04_nearby_section_sensitivity","FigS05_future_response_updates","FigS06_independent_extrema", ...
 "FigS07_scale_robustness","Fig_S8_joint_information_scale","FigS10_weight_assignment"];
heights=[0 355.5 354 284.25 447 382.5 319.5 303 381 313.5 334.5 315 191.25 327 304.5 324 343.5 364.5 355.5 336 331];
for n=selection
 k=n-88*(n>100)-(n==110);name=names(k);h=heights(k);
 f=figure('Visible','off','Color','w','Units','points','Position',[15 15 510 h], ...
 'PaperUnits','points','PaperPositionMode','manual','PaperSize',[510 h], ...
 'PaperPosition',[0 0 510 h],'MenuBar','none','ToolBar','none','Renderer','painters','InvertHardcopy','off', ...
 'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman', ...
 'DefaultLegendFontName','Times New Roman','DefaultLegendInterpreter','tex','DefaultTextInterpreter','tex', ...
 'DefaultAxesFontSize',9.1,'DefaultAxesLabelFontSizeMultiplier',1.06, ...
 'DefaultTextFontSize',9.2,'DefaultAxesLineWidth',.60,'DefaultLineLineWidth',1.25, ...
 'DefaultLineMarkerSize',4.4,'DefaultAxesTickLabelInterpreter','tex');
 f.UserData=struct('height',h,'id',name);
 guard=onCleanup(@()close(f));
 fprintf('%s   %.1f x %.1f pt\n',name,f.Position(3:4));
 switch n
  case 2,example(f,root)
  case 3,precision(f,root)
  case 4,contraction(f,root)
  case 5,performance(f,root)
  case 6,external(f,root)
  case 7,joint(f,root)
  case 8,threshold(f,root)
  case 9,attribution(f,root)
  case 10,competition(f,root)
  case 11,localization(f,root)
  case 12,orderloss(f,root)
  case 101,independent(f,root)
  case 102,response(f,root)
  case 103,solver(f,root)
  case 104,heightStudy(f,root)
  case 105,updates(f,root)
  case 106,bernstein(f,root)
  case 107,scaleStudy(f,root)
  case 108,jointStudy(f,root)
  case 110,weighting(f,root)
 end
 z=findall(f,'-isa','matlab.graphics.chart.decoration.ConstantLine');
 for j=1:numel(z)
  a=z(j).Alpha;
  z(j).Color=a*z(j).Color+(1-a)*[1 1 1];
  z(j).Alpha=1;
  if isprop(z(j),'Layer'),z(j).Layer='bottom';end
 end
 drawnow;
 set(f,'Name','','FileName','','PaperPositionMode','manual','PaperSize',[510 h],'PaperPosition',[0 0 510 h]);
 assert(all(abs(f.Position(3:4)-[510 h])<1.0))
 dest=fullfile(out,name);
 A=findall(f,'Type','axes');
 assert(all(arrayfun(@(a)isempty(a.Title.String),A)))
 p=findall(f,'-regexp','Tag','^panel-[a-z]$');
 expected=[0 4 4 4 6 4 4 6 6 4 4 4 2 4 3 4 4 4 4 4 4];
 assert(numel(p)==expected(k));
 for j=1:numel(p),assert(any(arrayfun(@(a)strcmp(a.String,['(' char(96+j) ')']),p)));end
 savefig(f,dest+".fig");
 print(f,dest+".pdf",'-dpdf','-painters','-r300');
 if strcmp(mode,'all')
  print(f,dest+".svg",'-dsvg','-painters');
  print(f,dest+".emf",'-dmeta','-painters');
  print(f,dest+".png",'-dpng','-painters','-r240');
 end
 clear guard
end
end

function c=palette
c.n=[24 56 85]/255;c.t=[0 124 132]/255;c.r=[195 72 43]/255;
c.o=[186 112 7]/255;c.p=[113 75 151]/255;c.b=[55 112 174]/255;
c.g=[103 121 137]/255;c.l=[191 205 215]/255;c.k=[27 41 54]/255;c.w=[1 1 1];
c.hm=[c.n;c.t];c.hh={'o','s'};c.hs={'TC1-18','TC2-18'};
c.mc=[c.g;c.n;c.o;c.t];c.mk={'o','s','^','d'};
c.mt={'Separate','Conventional','Shared','Boundary'};
c.bc=[c.r;c.o;c.t;c.b;c.p;c.n];c.bm={'o','s','^','d','v','none'};
c.ls={'-','--','-.',':','-','--'};
end

function T=tab(root,n)
T=readtable(fullfile(root,'figures','data',[n '.csv']),'TextType','string');
end
function T=ext(root,n)
T=readtable(fullfile(root,'extensions',n),'TextType','string');
end
function z=boxat(f,r)
z=[r(1) f.UserData.height-r(2)-r(4) r(3) r(4)];
end
function ax=frame(f,r,x,y,xl,yl)
c=palette;
ax=axes(f,'Units','points','Position',boxat(f,r),'PositionConstraint','innerposition', ...
 'Layer','bottom','Box','on','TickDir','out','TickLength',[.013 .013], ...
 'XMinorTick','off','YMinorTick','off','XColor',c.k,'YColor',c.k, ...
 'GridColor',[.79 .83 .86],'GridAlpha',1,'MinorGridAlpha',0,'Color','w', ...
 'XGrid','off','YGrid','off','TickLabelInterpreter','tex');
hold(ax,'on');xlim(ax,x);ylim(ax,y);xlabel(ax,xl);ylabel(ax,yl);
ax.XAxis.Exponent=0;ax.YAxis.Exponent=0;
end
function flag(f,id,x,y)
c=palette;
a=annotation(f,'textbox',[.1 .1 .02 .03],'Units','points','Position',boxat(f,[x y 19 15]), ...
 'FitBoxToText','off','String',['(' id ')'],'LineStyle','none','EdgeColor','none','Color',c.n, ...
 'Margin',0,'VerticalAlignment','middle','HorizontalAlignment','left', ...
 'FontName','Times New Roman','FontSize',11.25,'FontWeight','bold','Interpreter','none','Tag',['panel-' id]);
a.Position=boxat(f,[x y 19 15]);
end
function dual(f,id,t)
flag(f,id(1),2.5,t);flag(f,id(2),258,t);
end
function a=note(ax,x,y,s,col,ha,fs)
if nargin<6,ha='left';end
if nargin<7,fs=8.9;end
a=text(ax,x,y,s,'Units','normalized','Color',col,'FontSize',fs,'HorizontalAlignment',ha,'VerticalAlignment','middle','Clipping','off','Interpreter','tex');
end
function a=ink(ax,x,y,s,col,ha,va)
if nargin<6,ha='center';end
if nargin<7,va='bottom';end
a=text(ax,x,y,s,'FontSize',8.9,'Color',col,'HorizontalAlignment',ha,'VerticalAlignment',va,'Interpreter','tex');
end
function u=key(ax,h,words,loc,n,fs)
if nargin<5,n=1;end
if nargin<6,fs=8.75;end
c=palette;
u=legend(ax,h,words,'Location',loc,'Box','off','Color','none','FontName','Times New Roman', ...
 'FontSize',fs,'TextColor',c.k,'NumColumns',n,'AutoUpdate','off','Interpreter','tex');
u.ItemTokenSize=[14 9];
end
function u=above(f,ax,h,words,y,n,x,fs)
if nargin<8,fs=8.75;end
if nargin<7,x=ax.Position(1)+ax.Position(3)/2;end
u=key(ax,h,words,'northeast',n,fs);u.Units='points';drawnow;
p=u.Position;p(1)=x-p(3)/2;p(2)=f.UserData.height-y-p(4);u.Position=p;
end
function h=series(ax,x,y,col,mk,sty,filled,ms)
if nargin<7,filled=false;end
if nargin<8,ms=4.3;end
mf=[1 1 1];if filled,mf=col;end
h=plot(ax,x,y,'Color',col,'Marker',mk,'LineStyle',sty,'LineWidth',1.15,'MarkerFaceColor',mf,'MarkerSize',ms);
end
function h=baseline(ax,y)
h=plot(ax,xlim(ax),[y y],'-','Color',[.70 .76 .80],'LineWidth',.6,'HandleVisibility','off');uistack(h,'bottom');
end
function a=betaAxis(a)
xticks(a,.5:.1:1);xticklabels(a,{'0.5','0.6','0.7','0.8','0.9','1.0'});
end
function z=budget(a,x)
a.XScale='log';a.XMinorTick='off';xticks(a,x);xticklabels(a,string(x));z=a;
end
function z=logy(a,e)
a.YScale='log';a.YMinorTick='off';yticks(a,10.^e);
yticklabels(a,compose("10^{%d}",e));z=a;
end
function z=logx(a,e)
a.XScale='log';a.XMinorTick='off';xticks(a,10.^e);
xticklabels(a,compose("10^{%d}",e));z=a;
end
function h=twoSigns(a,x,y,w)
c=palette;h=gobjects(1,2);
h(1)=bar(a,x,max(y,0),w,'FaceColor',c.t,'EdgeColor','none','ShowBaseLine','off');
h(2)=bar(a,x,min(y,0),w,'FaceColor',c.r,'EdgeColor','none','ShowBaseLine','off');
baseline(a,0);
end
function o=whisk(a,l,h,y,col,width,cap)
o=plot(a,[l h],[y y],'-','Color',col,'LineWidth',width);
plot(a,[l l NaN h h],[y-cap y+cap NaN y-cap y+cap],'-','Color',col,'LineWidth',1.12);
end
function c=percentScale(a)
c=100./a.direct_B;
end

function example(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',176);
q=tab(root,'Fig02_transfer_definitions');q1=q(q.panel=="a,b",:);assert(height(q1)==5)
A=@(t)interp1(q1.x,q1.f_A,t);B=@(t)interp1(q1.x,q1.f_B,t);
P=@(t) min(t.^5,t.^3);
F=@(u,v)P(A(v)-A(u))-P(B(v)-B(u));
a=frame(f,[40 18 157 120],[0 1],[1 2],'Lower endpoint {\it u}','Upper endpoint {\it v}');
[u,v]=meshgrid(linspace(0,1,161),linspace(1,2,161));z=F(u,v);
assert(min(z(:))>=-1e-12 && max(z(:))<2.4);
cm=interp1([0 .3 .6 .8 1],[.93 .96 .98;.58 .82 .85;.08 .55 .60;.08 .35 .48;.06 .17 .30],linspace(0,1,32));
colormap(a,cm);clim(a,[0 2.4]);a.Layer='top';
contourf(a,u,v,z,0:.075:2.4,'LineStyle','none');
plot(a,[.5 .5 NaN 0 1],[1 2 NaN 1.5 1.5],'-','Color',[1 1 1],'LineWidth',1.05);
x=[0 .5 5/6 1];y=interp1(q1.f_A,q1.x,1+A(x));
plot(a,x,y,'--','Color',c.k,'LineWidth',.92);
plot(a,[0 1],[1 2],'--','Color',c.k,'LineWidth',.92)

v1=fzero(@(v)(.5*v+.75)/sqrt(2)-(v-.5),[1.5 2]);
z1=F(.5,v1);z2=F(2-v1,1.5);assert(abs(z1-z2)<1e-13 && abs(z1-2.3929557958354915)<1e-13)
plot(a,[.5 2-v1],[v1 1.5],'p','LineStyle','none','Color',c.w,'MarkerFaceColor',c.r,'MarkerSize',8.4,'LineWidth',.85);
xticks(a,[0 .5 1]);yticks(a,[1 1.5 2])
a=frame(f,[205 18 7 120],[0 1],[0 2.4],'','{\it H}');
for i=1:32,rectangle(a,'Position',[0 (i-1)*.075 1 .075],'FaceColor',cm(i,:),'EdgeColor',cm(i,:),'LineWidth',.2);end
a.YAxisLocation='right';a.XTick=[];a.YTick=0:.6:2.4;
a=frame(f,[299 18 201 120],[0 2.64],[.5 3.5],'Largest {\it H}','');
yticks(a,1:3);yticklabels(a,{'Edges','Vertices','Perimeter'});
val=[z1 F(.5,1.5) F(0,1.5)];cols=[c.t;c.n;c.g];
for i=1:3
 barh(a,i,val(i),.58,'FaceColor',cols(i,:),'EdgeColor','none','ShowBaseLine','off');
 ink(a,val(i)-.065,i,sprintf('%.4f',val(i)),c.w,'right','middle');
end
xticks(a,0:.5:2.5);
q2=q(q.panel=="c",:);x=linspace(1.1,1.3,401);s=P(interp1(q2.x,q2.f_A,x))-P(interp1(q2.x,q2.f_B,x));
a=frame(f,[40 195 201 121],[1.1 1.3],[.712 .886],'Upper endpoint {\it v}  ({\it u} = 0)','Normalized {\it H}');
plot(a,x,s,'-','Color',c.n,'LineWidth',1.35);
xline(a,1.2,'--','Color',c.g,'LineWidth',.85);
[vm,j]=min(s);assert(abs(vm-.728)<1e-13 && abs(x(j)-1.2)<1e-13);
series(a,1.2,vm,c.r,'o','none',true,4.4);

xticks(a,1.1:.05:1.3);yticks(a,.75:.05:.85);
q3=q(q.panel=="d",:);u=[0 .25];v=[1 3];
h=P(interp1(q3.x,q3.f_A,v)-interp1(q3.x,q3.f_A,u))-P(interp1(q3.x,q3.f_B,v)-interp1(q3.x,q3.f_B,u));
for i=1:2
 xx=[295 405];a=frame(f,[xx(i) 195 95 121],[-.066 .316],[.68 3.32],'Lower {\it u}','');
 if i==1,ylabel(a,'Upper {\it v}');end
 xticks(a,[0 .25]);yticks(a,1:3)
 w=circshift([.99 .01],i-1);v0=w*h';co=c.t;if v0<0,co=c.r;end
 rectangle(a,'Position',[0 1 .25 2],'EdgeColor',c.l,'LineWidth',.85,'LineStyle','--');
 plot(a,.125,2,'+','LineWidth',1.2,'Color',c.g,'MarkerSize',5.3);
 scatter(a,u,v,288*w,co,'filled','MarkerEdgeColor','none');
 ink(a,.055,1.16,sprintf('%.2f',w(1)),c.k,'left','middle');
 ink(a,.195,2.84,sprintf('%.2f',w(2)),c.k,'right','middle');
 ink(a,.125,1.63,sprintf('%+.4f',v0),co,'center','middle');
end
end

function precision(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',181);
Q=tab(root,'Fig03_width_and_decision_summary');methods=["separate","standard","shared","sharp"];
L={'-','--','-.','-'};x=[7 28 112];build=["geometry","decision"];
for i=1:2
 left=44+(i-1)*254;t=Q(Q.builder==build(i),:);
 a=frame(f,[left 32 201 113],[4.7 167],[.0002 60],'Payload (KiB)','Interval width / {\it D}_B');
 logy(a,[-3 -2 -1 0 1]);budget(a,x);a.YGrid='on';h=gobjects(1,4);
 for j=1:4
  q=sortrows(t(t.method==methods(j),:),'boxes');p=q.width_median;
  assert(all(q.payload_KiB==x'))
  h(j)=errorbar(a,x'*exp(.10*(j-2.5)),p,p-q.width_min,q.width_max-p,'Color',c.mc(j,:),'LineStyle',L{j}, ...
   'Marker',c.mk{j},'MarkerFaceColor','w','MarkerSize',4,'LineWidth',1.13,'CapSize',5);
 end
 above(f,a,h,{'Separate','Conventional','Shared','Boundary'},1.5,2,left+98);
 a=frame(f,[left 199 201 120],[4.9 159],[-1.25 33],'Payload (KiB)','Resolved pairs');
 budget(a,x);yticks(a,[0 6 15 24 30]);
 q=sortrows(t(t.method=="sharp",:),'boxes');
 k=t.method~="sharp";assert(all(t.all_count(k)==0) && all(t.both_excluded_count(k)==0))
 r(1)=series(a,x,q.all_count,c.t,'d','-',false,5);
 r(2)=series(a,x,q.both_excluded_count,c.t,'d',':',true,3.5);
 r(3)=series(a,x,zeros(1,3),c.g,'+','--',true,4.3);
 if i==1,key(a,r,{'Boundary, all 30','Boundary, six excluded','Other bounds, both sets'},'northwest',1,8.6);
 else,key(a,r,{'Boundary, all 30','Boundary, six excluded','Other bounds, both sets'},'east',1,8.6);end
end
end

function contraction(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',141);
T=tab(root,'Fig04_original_archive');meth=["separate","standard","shared","sharp"];
xr={[-.35 1.75],[.6800 .6960];[-1.75 .35],[-.7360 -.7200]};
ticks={0:.5:1.5,.680:.004:.696;-1.5:.5:0,-.736:.004:-.720};
for i=1:2
 t=T(T.hotspot==string(c.hs{i}),:);u=percentScale(t);ref=t.change_pct;
 for j=1:2
  sel=1:4;if j==2,sel=3:4;end
  xx=[69 315];ww=[178 178];a=frame(f,[xx(j) 17+(i-1)*141 ww(j) 88],xr{i,j},[.5 numel(sel)+1.5],'Damage change (%)','');
  yticks(a,1:numel(sel)+1);yticklabels(a,[{'Full sum'} fliplr(c.mt(sel))]);xticks(a,ticks{i,j});
  if j==2,xtickformat(a,'%.3f');end
  if j==1,xline(a,0,'--','Color',c.g,'LineWidth',.75);end
  qref=plot(a,[ref ref],ylim(a),':','Color',c.g,'LineWidth',.80);uistack(qref,'bottom');
  series(a,ref,1,c.k,'d','none',true,4);
  for z=sel
   l=t.(meth(z)+"_lower")*u;h=t.(meth(z)+"_upper")*u;
   assert(l<=ref && ref<=h)
   whisk(a,l,h,6-z,c.mc(z,:),1.84,.13);
  end
 end
end
end

function timing(a,t,L)
c=palette;h=gobjects(1,2);
for j=1:2
 q=t(t.hotspot==string(c.hs{j}),:);assert(height(q)==4)
 y=q.median_ms;
 h(j)=errorbar(a,(1:4)'+.165*(j-1.5),y,y-q.min_ms,q.max_ms-y,'LineStyle','none', ...
 'Marker',c.hh{j},'MarkerSize',4.3,'LineWidth',1.1,'CapSize',5.4,'Color',c.hm(j,:),'MarkerFaceColor',c.hm(j,:));
end
xticks(a,1:4);xticklabels(a,L);xtickangle(a,0);
if contains(L{1},'ull'),key(a,h,c.hs,'northeast',1);else,key(a,h,c.hs,'southwest',1);end
end
function Q=pointdata(root)
T=ext(root,'future_response/results/response_updates/point_results.csv');
Q=T(T.is_control==0,:);
assert(height(Q)==16 && isequal(Q.scenario(1:8),Q.scenario(9:16)))
end
function h=updateError(a,Q)
c=palette;h=gobjects(1,3);
for j=1:2
 r=Q(Q.hotspot==string(c.hs{j}),:);
 h(j)=series(a,(1:8)+(j-1.5)*.22,abs(r.K2_contrast_error_pp),c.hm(j,:),c.hh{j},'none',true,4);
end
z=max(reshape(abs(Q.rebuilt_contrast_error_pp),8,2),[],2);
assert(all(z>0))
h(3)=series(a,1:8,z,c.r,'x','none',true);
xticks(a,1:8);logy(a,-13:4:0);
end
function frozen(a,root)
c=palette;T=ext(root,'future_response/results/response_updates/query_results.csv');
T=T(T.is_control==0,:);m=["geometry","decision"];q=[128 512 2048];y=zeros(2,3);
allh=gobjects(1,2);
for j=1:2
 for k=1:3
  t=T(T.builder==m(j) & T.cells==q(k),:);

  y(j,k)=sum(t.resolved);assert(height(t)==48 && sum(t.K2_sign_mismatch)==0)
 end
 allh(j)=series(a,q*40/1024,y(j,:),c.hm(j,:),c.hh{j},'-',true);
end
assert(isequal(y,[33 37 45;42 45 48]))
budget(a,[5 20 80]);yticks(a,[32 36 40 44 48])
hk=plot(a,xlim(a),[48 48],'--','Color',c.g,'LineWidth',.86);uistack(hk,'bottom');

key(a,allh,{'Geometry','Response-informed'},'southeast',1,8.5);
note(a,.055,.932,'K2 signs (48/48)',c.g,'left',8.35);
end

function performance(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',148);dual(f,'ef',296);
left=[45 299];wid=201;top=[17 165 313];h=96;
a=frame(f,[left(1) top(1) wid h],[.55 4.45],[.055 1900],'','Query time (ms)');
logy(a,-1:3);
timing(a,tab(root,'Fig05_timing_summary'),{'Bundle','Boundary','Direct','K2'})
U=tab(root,'Fig05_K2_pair_accuracy');R=ext(root,'scale_robustness/results/scale_sensitivity/scale_margins.csv');
for i=1:2
 if i==1,T=U;lim=[-.055 1.17];yl='K2 error / {\it D}_B (10^{-15})';else,T=R;lim=[.00055 .150];yl='Critical amplitude (%)';end
 a=frame(f,[left(2) top(i*2-1) wid h],[.35 15.65],lim,'Pair index within hotspot',yl);
 if i==2,logy(a,-3:-1);else,yticks(a,0:.2:.8);end
 for j=1:2
  t=sortrows(T(T.hotspot==string(c.hs{j}),:),{'beta_A','beta_B'});
  if i==1,v=t.k2_error_nominal*1e15;else,v=t.upper_margin_pct;end
  r(j)=series(a,(1:15)+(j-1.5)*.37,v,c.hm(j,:),c.hh{j},'none',true,3.4);
 end
 xticks(a,[1 5 10 15]);
 if i==1,key(a,r,c.hs,'northeast',2,8.5);else,key(a,r,c.hs,'southwest',1,8.5);end
end
a=frame(f,[left(1) top(2) wid h],[.4 8.6],[1e-15 10],'Prescribed update index','Absolute error (pp)');
k=updateError(a,pointdata(root));
key(a,k,{'K2, TC1-18','K2, TC2-18','Refit, maximum'},'west',1,8.5);
a=frame(f,[left(2) top(2) wid h],[3.8 100],[31 51],'Support and mass payload (KiB)','Resolved signs (of 48)');
frozen(a,root)
g=ext(root,'comparison_figures/results/computational_performance/panel_e_global_gap.csv');
a=frame(f,[left(1) top(3) wid h],[0 45],[.002 2.2],'Verification case','Bracket gap / 10^{-10}');
logy(a,-2:0);gt=plot(a,xlim(a),[1 1],'--','Color',c.g,'LineWidth',.85);
key(a,gt,{'Tolerance'},'east',1,8.5);
series(a,g.case_index,g.gap_over_tolerance,c.n,'o','none',true,2.9);
xticks(a,[1 10 20 30 40 44]);
end

function external(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',194);
T=tab(root,'Fig06_sensitivity');xmax=T.common_max_mm(1);
for i=1:2
 a=frame(f,[40+(i-1)*254 17 205 143],[0 xmax],[-6 380],'Loaded-end displacement (mm)','Load (kN)');
 n=sprintf('Fig06_BG10.9-%d_',i);q=tab(root,[n 'source_prefix']);
 t=tab(root,[n '33knots']);s=tab(root,[n '65knots']);
 h(1)=plot(a,q.loaded_end_Pot1_mm,q.load_kN,'-','Color',c.g,'LineWidth',.72);
 h(2)=plot(a,t.displacement_mm,t.load_kN,'-','Color',c.n,'LineWidth',1.42);
 h(3)=plot(a,s.displacement_mm,s.load_kN,'--','Color',c.r,'LineWidth',1.13);
 xticks(a,0:.5:3);yticks(a,0:100:300);
 key(a,h,{'Pre-peak data','33 knots','65 knots'},'southeast');
 if i==1,dmax=.12;fmax=80;else,dmax=.66;fmax=210;end
 in=frame(f,[59+(i-1)*254 22 44 25],[0 dmax],[0 fmax],'','');
 in.FontSize=8.1;xticks(in,[0 dmax]);yticks(in,[0 fmax/2 fmax]);xtickangle(in,0);
 plot(in,q.loaded_end_Pot1_mm,q.load_kN,'-','Color',c.g,'LineWidth',.76);
 plot(in,t.displacement_mm,t.load_kN,'-','Color',c.n,'LineWidth',1.25);
 plot(in,s.displacement_mm,s.load_kN,'--','Color',c.r,'LineWidth',1.06);
end
a=frame(f,[40 213 233 112],[.4 12.6],[-.5 10.7],'','Contrast shift (%)');
h(1)=series(a,(1:12)-.135,100*T.knots_change_normalized,c.r,'o','none',false,4.2);
h(2)=series(a,(1:12)+.135,100*T.measure_change_normalized,c.t,'s','none',false,3.75);
xticks(a,1:12);xticklabels(a,T.group);xtickangle(a,50);yticks(a,0:2:10);

key(a,h(1:2),{'33 to 65 knots','129 to 257 nodes'},'northeast',1,8.55);
q=tab(root,'Fig06_decision_counts');
a=frame(f,[315 213 184 112],[.5 4.5],[0 12],'','Resolved pairs (of 12)');
b=bar(a,1:4,[q.resolved_64 q.resolved_256],.90,'grouped','EdgeColor','none');
b(1).FaceColor=c.n;b(2).FaceColor=c.t;
xticks(a,1:4);xticklabels(a,c.mt);xtickangle(a,32);yticks(a,0:3:12)
key(a,b,{'64 cells','256 cells'},'northwest');
for j=1:2
 for l=1:4
  val=b(j).YData(l);ink(a,l+(j-1.5)*.288,val+.11,sprintf('%d',val),c.k);
 end
end
end

function joint(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',158);
T=tab(root,'Fig07_response_curves');Q=tab(root,'Fig07_queries');Z=tab(root,'Fig07_zero_controls');
a=frame(f,[39 17 196 105],[-5 205],[39 213],'Tensile load {\it F} (kN)','Bolt stress (MPa)');
x=[60 80 100];col=[c.b;c.o;c.n];mk={'o','s','^'};h=gobjects(1,3);
for i=1:3
 t=T(T.preload_kN==x(i),:);
 assert(t.separation_kN(2)==x(i)/.8)
 h(i)=series(a,t.load_kN(1:2),t.stress_MPa(1:2),col(i,:),mk{i},'-',true,4.1);
end
h(4)=plot(a,[75 200],[75 200],'-','Color',c.g,'LineWidth',1.15);
for i=1:3
 series(a,x(i)/.8,x(i)/.8,col(i,:),mk{i},'none',true,4.3);
end
xticks(a,0:50:200);
key(a,h,{'60 kN','80 kN','100 kN','Separated'},'northwest',2,8.45);
h=h(1:3);
a=frame(f,[313 23 184 99],[-70 540],[.52 4.48],'Damage change (%)','Preload (kN) / cells');
xline(a,0,':','Color',c.k,'LineWidth',.75)
q=sortrows(Q,{'preload_A_kN','boxes'},{'descend','descend'});
lb=strings(1,4);
for i=1:4
 d=percentScale(q(i,:));lb(i)=sprintf('%d / %d',q.preload_A_kN(i),q.boxes(i));
 r(1)=whisk(a,q.separate_lower(i)*d,q.separate_upper(i)*d,i,c.g,1.2,.105);
 r(2)=whisk(a,q.sharp_lower(i)*d,q.sharp_upper(i)*d,i,c.t,2.1,.15);
 r(3)=series(a,q.change_pct(i),i,c.k,'d','none',true,4.15);
end
xticks(a,[0 200 400]);yticks(a,1:4);yticklabels(a,lb);
above(f,a,r,{'Separate','Boundary','Full sum'},1.5,3,398,8.6);
a=frame(f,[39 176 196 104],[-1.5 51.5],[-.6 10.8],'Load range (kN)','Stress range (MPa)');
for j=1:3
 u=linspace(0,50,31);v=interp1(T.load_kN(T.preload_kN==x(j)),T.stress_MPa(T.preload_kN==x(j)),u);
 assert(max(abs(v-v(1)-.2*u))<1e-12);
 h(j)=series(a,u,v-v(1),col(j,:),mk{j},'-',true,4.5);
 h(j).MarkerIndices=j:3:31;
end
for j=1:2,h(j).LineStyle='none';end
h(3).LineStyle='none';hC=plot(a,[0 50],[0 10],'-','Color',c.g,'LineWidth',.95);uistack(hC,'bottom')
xticks(a,0:10:50);yticks(a,0:2:10);
key(a,h,{'60 kN','80 kN','100 kN'},'northwest',1,8.5);
a=frame(f,[318 176 179 104],[-145 145],[.5 5.5],'Damage change (%)','');
assert(all(Z.direct_zero_exact==1 & Z.raw_sharp_zero_exact==1));
assert(all(Z.sharp_lower==Z.sharp_lower(1)) && all(Z.separate_upper==Z.separate_upper(1)));
qref=plot(a,[0 0],ylim(a),':','Color',c.g,'LineWidth',.80);uistack(qref,'bottom');
m=["separate","standard","shared","sharp"];
for j=1:4
 d=percentScale(Z(1,:));l=Z.(m(j)+"_lower")(1)*d;u=Z.(m(j)+"_upper")(1)*d;
 whisk(a,l,u,6-j,c.mc(j,:),1.8,.15);
end
series(a,0,1,c.k,'d','none',true,4);
yticks(a,1:5);yticklabels(a,[{'Full sum'} fliplr(c.mt)]);xticks(a,[-100 -50 0 50 100]);
end

function threshold(f,root)
c=palette;Q=tab(root,'Fig08_threshold_coverage');x=[7 28 112];ts=[-.5 0 .5];
bb=["geometry" "decision"];kk=["separate_combination" "direct_functional"];ss=["all" "both_excluded"];
leg={'Geometry, combined','Geometry, direct','Informed, combined','Informed, direct'};
h=gobjects(1,4);
for i=1:6
 row=1+(i>3);j=mod(i-1,3)+1;idx=char(96+i);
 xo=169*(j-1);yo=[18 160];flag(f,idx,xo+2.5,yo(row));
 yl='Resolved pairs (of 30)';y=[-1.6 35];yt=0:10:30;
 if row==2,yl='Resolved pairs (of 6)';y=[-.36 7.2];yt=0:2:6;end
 if j~=1,yl='';end
 a=frame(f,[34+xo yo(row)+15 128 96],[4.55 176],y,'',yl);
 if row==2,xlabel(a,'Payload (KiB)');end
 budget(a,x);yticks(a,yt);
 for z=1:2
  for l=1:2
   r=sortrows(Q(Q.subset==ss(row)&Q.builder==bb(z)&Q.construction==kk(l)&Q.threshold_pct==ts(j),:),'boxes');
   assert(height(r)==3 && all(r.payload_KiB'==x))
   sty={'--','-'};ms=[4.0 3.65];
   xx=x*exp((2*z+l-4.5)*.184);
   if j==2,xx=x*exp((z-1.5)*.235);ms=[5.5 2.15];end
   h(2*z+l-2)=series(a,xx,r.resolved,c.hm(z,:),c.hh{z},sty{l},l==2,ms(l));
   h(2*z+l-2).LineWidth=1.05;
   linevalues{z,l}=r.resolved;
  end
 end
 if j==2
 for z=1:2
  xx=x*exp((z-1.5)*.235);
  for l=1:2,series(a,xx,linevalues{z,l},c.hm(z,:),c.hh{z},'none',l==2,ms(l));end
 end
 end
 label={'{\it\tau} = -0.5%','{\it\tau} = 0','{\it\tau} = +0.5%'};
 note(a,.05,.926,label{j},c.k,'left',8.85);
 if i==1,above(f,a,h,leg,.55,4,255,8.65);end
end
end

function attribution(f,root)
c=palette;Q=tab(root,'Fig09_interval_attribution');
for s=1:3
 y0=(s-1)*124;lab='abcdef';dual(f,lab(2*s-1:2*s),y0);
 for i=1:2
  q=sortrows(Q(Q.hotspot==string(c.hs{i}) & Q.beta_A==.5,:),'interval');
  assert(height(q)==30);u=q.load_lo_kNm/1e3;v=q.load_hi_kNm/1e3;x=(u+v)/2;
  ys={[-.21 .84],[-.06 4.94],[-.815 .815]};
  if s==3
   ys{3}=[-.074 .81];if i==2,ys{3}=[-.81 .074];end
  end
  yl={'{\it\delta}{\it s}_{\it j} (10^{-3} MPa/(kN m))','{\it K}_{\it j} (10^{-3} kN m/MPa)','Damage contribution (%)'};
  a=frame(f,[47+(i-1)*252 16+y0 201 85.5],[-525 525],ys{s},'',yl{s});
  xticks(a,[-500 -250 0 250 500]);
  switch s
   case 1
    h=twoSigns(a,x,1e3*q.slope_difference_MPa_per_kNm,.94);
    key(a,h,{'Positive','Negative'},'northeast',2,8.3);
    yticks(a,[-.2 0 .4 .8]);
    z=frame(f,[166+252*(i-1) 40 72 27],[15.5 20.5],[-.003 .003],'','');
    z.FontSize=8.1;xticks(z,16:20);yticks(z,[-.003 0 .003]);
    twoSigns(z,16:20,1e3*q.slope_difference_MPa_per_kNm(16:20),.79);
   case 2
    bar(a,x,q.sensitivity_K_kNm_per_MPa*1e3,.94,'EdgeColor','none','FaceColor',c.n,'ShowBaseLine','off');yticks(a,0:2:4);
   case 3
    b=twoSigns(a,x,q.contribution_pct_DB,.94);l=[u(1);v];z=[0;q.cumulative_change_pct];
    b(3)=series(a,l,z,c.n,'o','-',false,3.7);b(3).MarkerIndices=numel(l);
    pos={'northwest','southwest'};
    key(a,b,{'Positive','Negative','Cumulative'},pos{i},1,8.65);
    if i==1,yticks(a,0:.2:.8);else,yticks(a,-.8:.2:0);end
    xlabel(a,'Equivalent {\it M}_y (10^3 kN m)')
  end
 end
end
end

function competition(f,root)
c=palette;Q=tab(root,'Fig10_preload_competition_data');dual(f,'ab',0);dual(f,'cd',149);
for i=1:2
 t=sortrows(Q(Q.hotspot==string(c.hs{i}),:),'beta_A');
 xpos=42+(i-1)*254;
 a=frame(f,[xpos 17 201 109],[.445 1.055],[-.86 .86],'','Interval totals (%)');
 xticks(a,.5:.1:1);betaAxis(a);
 p=bar(a,t.beta_A,t.positive_contribution_pct,.70,'FaceColor',c.t,'EdgeColor','none','ShowBaseLine','off');
 n=bar(a,t.beta_A,t.negative_contribution_pct,.70,'FaceColor',c.r,'EdgeColor','none','ShowBaseLine','off');
 baseline(a,0);
 h=series(a,t.beta_A,t.change_pct,c.k,'d','none',true,4.2);
 pos={'southwest','northwest'};
 key(a,[p n h],{'Positive','Negative','Net'},pos{i},1,8.6);
 a=frame(f,[xpos 171 201 105],[.445 1.055],[0 31.5],'Preload factor {\it\beta}','Intervals (of 30)');
 b=bar(a,t.beta_A,[t.positive_slope_intervals t.negative_slope_intervals t.zero_slope_intervals],.70,'stacked','EdgeColor','none');
 b(1).FaceColor=c.t;b(2).FaceColor=c.r;b(3).FaceColor=c.g;
 assert(all(t.positive_slope_intervals+t.negative_slope_intervals+t.zero_slope_intervals==30));
 yticks(a,0:10:30);betaAxis(a);above(f,a,b,{'Positive','Negative','Zero'},148.7,3);
end
end

function [h,lab]=betaplot(a,x,y,num)
c=palette;h=gobjects(1,num);lab=cell(1,num);
for j=1:num
 h(j)=series(a,x,y(:,j),c.bc(j,:),c.bm{j},c.ls{j},false,3.3);
 if j<6
  if numel(x)==12,h(j).MarkerIndices=unique([5+j 11]);else,h(j).MarkerIndices=unique([j:6:28]);end
 end
 lab{j}=sprintf('{\\it\\beta} = %.1f',.4+j/10);
end
end
function co=signcolor(u)
c=palette;p=c.t;if u<0,p=c.r;end
co=c.w+(p-c.w)*min(1,abs(u));
end
function localization(f,root)
c=palette;T=tab(root,'Fig11_interval_contribution_data');
cap=.4;assert(max(abs(T.contribution_pct_DB))<cap);
dual(f,'ab',0);dual(f,'cd',161);
for i=1:2
 t=T(T.hotspot==string(c.hs{i}),:);xleft=41+254*(i-1);
 a=frame(f,[xleft 17 204 84],[-168.30 201.96],[.45 1.05],'Equivalent {\it M}_y (10^3 kN m)','Preload factor {\it\beta}');
 C=zeros(31,6);
 for j=1:6
  q=sortrows(t(abs(t.beta_A-(.4+j/10))<1e-9,:),'interval');
  x=q.load_lo_kNm/1000;xn=q.load_hi_kNm/1000;u=q.contribution_pct_DB;
  assert(all(u([1:10 22:30])==0))
  for l=11:21
   co=signcolor(u(l)/cap);
   rectangle(a,'Position',[x(l) q.beta_A(l)-.05 xn(l)-x(l) .1],'EdgeColor',c.w,'FaceColor',co,'LineWidth',.27);
  end
  C(2:end,j)=q.cumulative_change_pct;
 end
 a.Layer='top';xticks(a,-100:100:200);yticks(a,.5:.1:1);ytickformat(a,'%.1f');
 for v=.55:.1:.96,yline(a,v,'-','Color',[.83 .86 .89],'LineWidth',.34);end
 for v=x(12:21)',xline(a,v,'-','Color',[.86 .89 .90],'LineWidth',.27);end
 a=frame(f,[xleft 177 204 119],[-168.30 201.96],[-.82 .82],'Upper boundary (10^3 kN m)','Cumulative contribution (%)');
 xticks(a,-100:100:200);
 [h,la]=betaplot(a,[x(11);xn(11:21)],C(11:22,:),6);
 pos={'southwest','northwest'};
 key(a,h,la,pos{i},2,8.5);
end
a=frame(f,[252 142 152 6],[-cap cap],[0 1],'','');
for j=0:99
 cc=signcolor((j-49.5)/49.5);
 rectangle(a,'Position',[-cap+j*cap/50 0 cap/50 1],'FaceColor',cc,'EdgeColor',cc,'LineWidth',.54);
end
a.Layer='top';a.YTick=[];xticks(a,[-.4 -.2 0 .2 .4]);a.TickLength=[.008 .008];
note(a,-.065,.52,'Contribution / nominal damage (%)',c.k,'right',9.2);
end

function independent(f,root)
c=palette;dual(f,'ab',0);
T=tab(root,'FigS01_aggregate_reference');Q=tab(root,'FigS01_local_precision');
a=frame(f,[43 27 199 123],[-1 184],[0 1.45],'Query index','Maximum discrepancy (10^{-15})');
y=1e15*max([T.direct_A_normalized_error T.direct_B_normalized_error T.difference_normalized_error],[],2);
assert(numel(y)==182 && max(y)<1.36);
series(a,1:numel(y),y,c.t,'o','none',true,1.45);
xticks(a,[1 45 90 135 182]);yticks(a,0:.2:1.4);
a=frame(f,[304 27 196 123],[.6 13.4],[1e-18 1e-8],'Diagnostic record','Normalized error');
logy(a,-18:2:-8);xticks(a,[1 3 5 7 9 11 13]);
h(1)=series(a,1:13,Q.naive_h_normalized_error,c.r,'o','none',false,4.1);
h(2)=series(a,1:13,Q.stable_h_normalized_error,c.t,'s','none',false,3.8);
h(3)=plot(a,xlim(a),[1e-10 1e-10],'--','Color',c.g,'LineWidth',.84);uistack(h(3),'bottom');
above(f,a,h,{'Subtraction','Range integral','Criterion'},4,3,391,8.5);
end

function response(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',158);
T=tab(root,'FigS02_response_diagnostics');
Q=tab(root,'FigS02_centred_response_differences');
a=frame(f,[41 17 201 105],[.476 1.024],[-.85 .93],'Preload factor {\it\beta}','Damage change (%)');
baseline(a,0);betaAxis(a);
for j=1:2
 t=sortrows(T(T.hotspot==string(c.hs{j}),:),'beta');
 h(j)=series(a,t.beta,t.change_pct,c.hm(j,:),c.hh{j},'-',true,4.15);
 if j==1,h(j).MarkerSize=5.1;else,h(j).MarkerSize=3.4;end
end
key(a,h,c.hs,'northeast',1,8.5);
a=frame(f,[295 17 204 105],[.45 4.55],[-.87 .88],'','Cycle contributions (%)');
t=sortrows(T(ismember(T.beta,[.5 .9]),:),{'hotspot','beta'});
p=bar(a,1:4,100*t.positive_contribution./t.reference_damage,.64,'FaceColor',c.t,'EdgeColor','none','ShowBaseLine','off');
n=bar(a,1:4,100*t.negative_contribution./t.reference_damage,.64,'FaceColor',c.r,'EdgeColor','none','ShowBaseLine','off');
baseline(a,0);h=series(a,1:4,t.change_pct,c.k,'d','none',true,4.0);
key(a,[p n h],{'Positive','Negative','Net'},'northeast',1,8.45);xticks(a,1:4);
xticklabels(a,{'TC1, 0.5','TC1, 0.9','TC2, 0.5','TC2, 0.9'});xtickangle(a,0)
for j=1:2
 a=frame(f,[43+(j-1)*254 177 201 111],[-530 540],[-142 9],'Equivalent {\it M}_y (10^3 kN m)','Centred difference (MPa)');
 xticks(a,-500:250:500);yticks(a,-125:25:0);baseline(a,0);
 Y=zeros(31,5);
 for b=1:5
  q=sortrows(Q(Q.hotspot==string(c.hs{j}) & abs(Q.beta_A-.4-.1*b)<1e-8,:),'load_kNm');
  Y(:,b)=q.centred_difference_MPa;
 end
 [hh,lab]=betaplot(a,q.load_kNm/1000,Y,5);
 key(a,hh,lab,'southeast',2,8.5);
end
end

function solver(f,root)
c=palette;dual(f,'ab',0);flag(f,'c',2.5,154);
T=tab(root,'FigS03_timing_summary');Q=tab(root,'FigS03_registered_comparison');
a=frame(f,[42 18 202 97],[.55 4.45],[4 5500],'','Query time (ms)');
logy(a,1:3);
timing(a,T(T.method~="K2_pair",:),{'Full','Reduced','Direct','Bundle'});
a=frame(f,[294 18 206 97],[.5 3.5],[0 2.24],'','Discrepancy (10^{-15})');
z=1e15*[max(Q.bound_difference_normalized) max(Q.interval_difference_normalized) max(Q.arg_witness_value_error_normalized)];
bar(a,1:3,z,.62,'FaceColor',c.t,'EdgeColor','none');
for j=1:3
 s=sprintf('%.4f',z(j));if z(j)==0,s='0';end
 ink(a,j,z(j)+.035,s,c.k);
end
xticks(a,1:3);xticklabels(a,{'Extrema','Other bounds','Witnesses'});xtickangle(a,0)
a=frame(f,[43 171 456 101],[.45 3.55],[5 160000],'','Edge events');
logy(a,1:5);t=sortrows(Q(Q.boxes==14981,:),'case_file');assert(height(t)==2)
x=[t.reduced_edges t.excluded_edges t.full_degree_fallback_edges]';
b=bar(a,1:3,x,.83,'grouped','EdgeColor','none','BaseValue',5);
b(1).FaceColor=c.n;b(2).FaceColor=c.t;key(a,b,c.hs,'northeast');
xticks(a,1:3);xticklabels(a,{'Reduced solve attempted','Algebraic exclusion','Full-degree fallback'});xtickangle(a,0);
for j=1:2
 for i=1:3
  lab=sprintf('%d',x(i,j));if numel(lab)>3,lab=[lab(1:end-3) ',' lab(end-2:end)];end
  ink(a,i+.286*(j-1.5),x(i,j)*1.08,lab,c.k);
 end
end
end

function heightStudy(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',159);
H=tab(root,'FigS04_height_sensitivity_data');
T=readtable(fullfile(root,'height_sensitivity','inputs','cache_case_weights.csv'),'TextType','string');
dlcs=unique(T.DLC);assert(numel(dlcs)==7 && height(T)==342)
n=zeros(7,2);z=[115 117];
for j=1:2
 fid=fopen(fullfile(root,'height_sensitivity','inputs',sprintf('cycles%d.bin',z(j))),'r','ieee-le');assert(fid>0)
 u=fread(fid,[4 Inf],'double')';fclose(fid);
 assert(all(u(:,4)>=1 & u(:,4)<=342 & fix(u(:,4))==u(:,4)))
 for k=1:7,n(k,j)=sum(T.DLC(u(:,4))==dlcs(k));end
end
assert(isequal(sum(n),[181009 180627]))
a=frame(f,[48 17 198 105],[-239 12],[.5 7.5],'Change in cycle rows','Load case');
dy=n(:,2)-n(:,1);barh(a,1:7,dy,.61,'FaceColor',c.b,'EdgeColor','none','ShowBaseLine','off');
a.YDir='reverse';yticks(a,1:7);yticklabels(a,erase(dlcs,'dlc'));xticks(a,-200:50:0);
for j=1:7,ink(a,dy(j)-5,j,sprintf('%d',dy(j)),c.k,'right','middle');end
a.UserData=struct('dlc',dlcs,'rows115',n(:,1),'rows117',n(:,2));
for q=1:3
 left=[298 49 298];yy=[17 176 176];w=[201 197 201];
 lim={[-.86 1.07],[-.797 -.778],[-.72 .72]};
 ylab={'Paired change (%)','Individual shift (%)','Paired shift (10^{-3} pp)'};
 a=frame(f,[left(q) yy(q) w(q) 108],[.472 1.028],lim{q},'Preload factor {\it\beta}',ylab{q});
 betaAxis(a);
 if q~=2,baseline(a,0);else,yticks(a,-.795:.005:-.780);ytickformat(a,'%.3f');end
 if q==1
  for j=1:2
   p=sortrows(H(H.hotspot==string(c.hs{j}),:),'beta_A');
   h(2*j-1)=series(a,p.beta_A,p.paired_change115_pct,c.hm(j,:),c.hh{j},'-',false,6.1);
   h(2*j)=series(a,p.beta_A,p.paired_change117_pct,c.hm(j,:),c.hh{j},'none',true,2.1);
  end
  key(a,h,{'TC1, 11.5 m','TC1, 11.7 m','TC2, 11.5 m','TC2, 11.7 m'},'northeast',2,8.25);
 else
  for j=1:2
   p=sortrows(H(H.hotspot==string(c.hs{j}),:),'beta_A');
   v=p.individual_height_change_A_pct;if q==3,v=1e3*p.paired_change_shift_percentage_points;end
   r(j)=series(a,p.beta_A,v,c.hm(j,:),c.hh{j},'-',true,4.15);
  end
  if q==2,key(a,r,c.hs,'east');else,key(a,r,c.hs,'southeast');end
 end
end
end

function updates(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',163);
x=load(fullfile(root,'extensions','future_response','results','response_updates','response_suite.mat'),'C');
C=x.C;names=["shift_p05","stiffness_p20","combined_p"];cols=[c.n;c.t;c.r];
a=frame(f,[42 18 203 110],[0 1],[-.048 .032],'Normalized load','Change / stress span');
h=gobjects(1,3);sty={'--',':','-'};
for j=1:3
 p=C([C.hotspot]=="TC1-18" & [C.scenario]==names(j));B=p.B;
 u=linspace(B.x(1),B.x(end),401)';m=(u-B.x(1))/(B.x(end)-B.x(1));
 v=(interp1(p.A.x,p.A.y,u)-interp1(B.x,B.y,u))/(B.y(end)-B.y(1));
 h(j)=plot(a,m,v,'Color',cols(j,:),'LineStyle',sty{j},'LineWidth',1.35);
end
uistack(h(1),'top');yticks(a,-.04:.02:.02);
key(a,h,{'Shift +0.05','Slope factor 1.2','Both'},'northwest',1,8.55);
a=frame(f,[301 18 197 110],[.38 8.62],[-2.12 1.6],'Prescribed update index','Signed K2 error (pp)');
P=pointdata(root);Z=reshape(P.K2_contrast_error_pp,8,2);
b=bar(a,1:8,Z,.88,'grouped','EdgeColor','none','ShowBaseLine','off');
b(1).FaceColor=c.n;b(2).FaceColor=c.t;baseline(a,0);xticks(a,1:8);yticks(a,-2:1);
key(a,b,c.hs,'northeast',2,8.65);
a=frame(f,[61 184 184 120],[.5 8.5],[.5 6.5],'Prescribed update index','Unresolved tasks (of 6)');
X=ext(root,'future_response/results/response_updates/query_results.csv');
t=X(X.is_control==0,:);B=["geometry","decision"];nc=[128 512 2048];Y=zeros(6,8);
a.YDir='reverse';a.Layer='top';a.TickLength=[0 0];yticks(a,1:6);xticks(a,1:8);
yticklabels(a,{'G 128','G 512','G 2048','I 128','I 512','I 2048'});
for i=1:6
 g=1+(i>3);u=t(t.builder==B(g)&t.cells==nc(mod(i-1,3)+1),:);
 for j=1:8
  w=u.resolved(u.scenario==P.scenario(j));assert(numel(w)==6)
  v=6-sum(w);Y(i,j)=v;
  fill=c.w+(c.hm(g,:)-c.w)*(.055+.945*v/6);
  rectangle(a,'Position',[j-.5 i-.5 1 1],'FaceColor',fill,'EdgeColor','w','LineWidth',.65);
  col=c.k;if v>=5,col=c.w;end
  ink(a,j,i,sprintf('%d',v),col,'center','middle');
 end
end
assert(isequal(48-sum(Y,2),[33;37;45;42;45;48]))
a.UserData=Y;yline(a,3.5,'Color',c.g,'LineWidth',.70);

a=frame(f,[327 184 172 120],[.32 45000],[.5 6.5],'Numerical payload (KiB)','');
x=[181009*24 87*24 29*24 128*40 512*40 2048*40]/1024;
logx(a,0:4);
b=barh(a,1:6,x,.57,'FaceColor',c.n,'BaseValue',.32,'ShowBaseLine','off','EdgeColor','none');
a.YDir='reverse';yticks(a,1:6);yticklabels(a,{'Full rows','Fixed K2','Refitted rule','128 cells','512 cells','2048 cells'});
for j=1:6
 k=sprintf('%.4f',x(j));if x(j)==fix(x(j)),k=sprintf('%d',x(j));end
 if j==1,ink(a,x(j)/1.22,j,k,c.w,'right','middle');else,ink(a,x(j)*1.19,j,k,c.k,'left','middle');end
end
end

function bernstein(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',178);
t=load(fullfile(root,'extensions','independent_extrema','runs','global_extrema','results.mat'),'rows','C','allR');
T=struct2table(t.rows);
assert(height(T)==44 && strcmp(T.case_id(3),'mixed_knee_edge') && strcmp(T.case_id(4),'mixed_knee_ridge'))
a=frame(f,[46 17 199 124],[.66 20000],[1e-12 1],'Subdivisions + 1','Global gap / {\it S}');
logx(a,[0 2 4]);logy(a,[-12 -9 -6 -3 0]);
col=[c.r;c.p];mk={'o','d'};
for j=1:2
 H=t.allR{2+j}.history;g=max(H(:,4)-H(:,3),H(:,6)-H(:,5));
 h(j)=series(a,H(:,1)+1,g,col(j,:),mk{j},'-',false,3.25);
end
h(3)=yline(a,1e-10,'--','Color',c.g,'LineWidth',.82);
key(a,h,{'Knee edge','Knee ridge','Tolerance'},'northeast',1,8.5);
a=frame(f,[303 17 194 124],[.76 490],[1e-4 5],'Initial triangles','Bernstein time (s)');
logx(a,[0 1 2]);logy(a,-4:0);
u=setdiff(1:height(T),[3 4]);
r(3)=series(a,T.initial_triangles(u),T.independent_seconds(u),c.t,'o','none',false,3.25);
r(3).LineWidth=.85;
for j=1:2
 r(j)=series(a,T.initial_triangles(2+j),T.independent_seconds(2+j),col(j,:),mk{j},'none',true,5);
end
assert(max(T.initial_triangles)<490)
key(a,r,{'Knee edge','Knee ridge','Other cases'},'northeast',1,8.5);
a=frame(f,[46 196 199 126],[1.65 20],[.00065 .022],'Segments per response','Bernstein time (s)');
a.XScale='log';a.XMinorTick='off';xticks(a,[2 4 8 16]);xticklabels(a,{'2','4','8','16'});
logy(a,[-3 -2]);idx=find(strcmp(T.group,'generated'));co=[c.n;c.t;c.o];sym={'o','s','^'};g=gobjects(1,3);
for j=1:3
 u=idx(j:3:end);g(j)=series(a,T.segments_A(u),T.independent_seconds(u),co(j,:),sym{j},'-',false,4.2);
end
key(a,g,{'Clipped square','Separated box','Overlapping box'},'northwest',1,8.5);
a=frame(f,[303 196 194 126],[.66 20000],[1e-13 1],'Subdivisions + 1','Maximum error / {\it S}');
logx(a,[0 2 4]);logy(a,[-12 -9 -6 -3 0]);
for i=1:2
 k=i+2;H=t.allR{k}.history;m=t.C(k).analytic(2)/t.allR{k}.scale;
 y1=H(:,6)-m;y2=m-H(:,5);assert(all(y1>0) && all(y2>0))
 u1(2*i-1)=plot(a,H(:,1)+1,y1,'-','Color',col(i,:),'LineWidth',1.1);
 u1(2*i)=plot(a,H(:,1)+1,y2,'--','Color',col(i,:),'LineWidth',1.1);
end
key(a,u1,{'Edge, upper','Edge, feasible','Ridge, upper','Ridge, feasible'},'northeast',1,8.5);
end

function scaleStudy(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',175);
T=ext(root,'scale_robustness/results/scale_sensitivity/scale_margins.csv');G=ext(root,'scale_robustness/results/scale_sensitivity/scale_grid.csv');
a=frame(f,[46 17 198 120],[.30 30.70],[4e-4 .16],'Pair index','Critical amplitude (%)');
logy(a,-3:-1);
for j=1:2
 q=T(T.hotspot==string(c.hs{j}),:);
 h(j)=series(a,q.pair_id,q.upper_margin_pct,c.hm(j,:),c.hh{j},'none',true,4);
end
xticks(a,[1 5 10 15 20 25 30]);
key(a,h,c.hs,'southwest',1,8.55);
a=frame(f,[297 17 201 120],[-.004 .107],[-1.4 31.5],'Scale amplitude (%)','Resolved signs (of 30)');
e=unique(G.epsilon_pct);e=e(e<=.1);y=arrayfun(@(v)sum(G.resolved(G.epsilon_pct==v)),e);
assert(isequal(y(:),[30;28;19;10;0]));
l(1)=stairs(a,[0;sort(T.upper_margin_pct);.105],[30;(29:-1:0)';0],'-','Color',c.n,'LineWidth',1.22);
l(2)=series(a,e,y,c.n,'o','none',true,4.1);
key(a,l,{'All margins','Test grid'},'northeast',1,8.6);xticks(a,0:.025:.10);yticks(a,0:5:30);
for j=1:2
 yy={[-.14 1.59],[-1.59 .14]};
 a=frame(f,[46+251*(j-1) 194 198 122],[-.005 .106],yy{j},'Scale amplitude (%)','Contrast / nominal damage (%)');
 p=T(T.hotspot==string(c.hs{j}) & T.beta_A==.5 & T.beta_B==1,:);
 g=G(G.pair_id==p.pair_id & G.epsilon_pct<=.1,:);
 baseline(a,0);
 b(3)=plot(a,p.upper_margin_pct*[1 1],ylim(a),':','Color',c.g,'LineWidth',.93);uistack(b(3),'bottom');
 b(1)=series(a,g.epsilon_pct,100*g.lower_over_nominal_DB,c.t,'o','-',false);
 b(2)=series(a,g.epsilon_pct,100*g.upper_over_nominal_DB,c.r,'s','--',false);
 xticks(a,0:.025:.1);
 pos={'northwest','southwest'};key(a,b,{'Lower','Upper','Critical scale'},pos{j},1,8.5);
end
end

function jointStudy(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',165);T=tab(root,'Fig_S8_joint_information_scale');
lim={[-5 41],[-27 29],[-.4 2.76],[-2.76 .6]};m=["geometry","decision"];
for k=1:4
 j=mod(k-1,2)+1;i=1+(k>2);q=[128 2048];
 a=frame(f,[44+254*(j-1) 20+(i-1)*164 200 113],[-.015 .115],lim{k},'Scale amplitude (%)','Contrast / nominal (%)');
 baseline(a,0);xticks(a,[0 .05 .1]);xticklabels(a,{'0','0.05','0.10'});
 b=T(T.cells==q(i)&T.hotspot==string(c.hs{j}),:);
 for z=1:3
  if z<=2
   u=sortrows(b(b.builder==m(z),:),'epsilon_pct');lo=u.lower_pct_DB;hi=u.upper_pct_DB;
   color=c.hm(z,:);sym=c.hh{z};
  else
   lo=u.full_measure_lower_pct_DB;hi=u.full_measure_upper_pct_DB;color=c.k;sym='d';
  end
  v=(lo+hi)/2;xx=u.epsilon_pct+(z-2)*.0068;h(z)=errorbar(a,xx,v,v-lo,hi-v,'Color',color, ...
   'Marker',sym,'MarkerSize',4.0,'MarkerFaceColor',c.w,'LineStyle','none','CapSize',6.4,'LineWidth',1.05);
  ok=lo>0 | hi<0;
  if any(ok),series(a,xx(ok),v(ok),color,sym,'none',true,4);end
 end
 above(f,a,h,{'Geometry','Informed','Full rows'},.1+(i-1)*164,3,144+254*(j-1),8.5);
end
end

function orderloss(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',158);
p=readtable(fullfile(root,'results','order_probability','order_probability.csv'),'TextType','string');
g=readtable(fullfile(root,'results','order_probability','order_frontiers.csv'),'TextType','string');
assert(height(p)==152 && height(g)==16400)
p=p(p.epsilon==.001,:);
z=g(g.epsilon==.001&g.builder=="decision"&g.cells==128&g.pair_id==26,:);
x=z.column/1024;y=min(1,z.inner_cut/1024);
assert(isequal(z.column,(0:1024)') && all(diff(y)>=0));
a=frame(f,[40 17 202 106],[0 1],[0 1],'Nominal scale rank','Half-preload scale rank');
a.TickDir='out';xticks(a,0:.2:1);yticks(a,0:.2:1);
x1=reshape([x(1:end-1) x(2:end)]',[],1);y1=repelem(y(2:end),2);
k=find(y1<1,1,'last');x1=x1(1:k);y1=y1(1:k);
h=patch(a,[x1;x1(end);0],[y1;1;1],[.826 .925 .925],'EdgeColor','none');
s=plot(a,[0 1],[0 1],'--','Color',c.g,'LineWidth',.9);
plot(a,x1,y1,'-','Color',c.t,'LineWidth',1.25)
q=p.supremum_lower(p.pair_id==26&p.builder=="decision"&p.cells==128&p.law=="uniform");
assert(abs(1-max(y(2:end)-x(1:end-1))-q)<1e-12)
v=plot(a,[0 q NaN q 1],[1-q 1 NaN 0 1-q],'Color',c.r,'LineStyle','--','LineWidth',1.02);
note(a,.143,.851,'Loss of guarantee',c.n,'left',8.9);
note(a,.63,.54,'Shared scale',c.g,'left',8.8);
note(a,.83,.328,'Cyclic shift',c.r,'center',8.9);
plot(a,q,1,'o','Color',c.r,'MarkerSize',3.6,'MarkerFaceColor',c.w);
plot(a,q,0,'o','Color',c.r,'MarkerSize',3.6,'MarkerFaceColor',c.r);
a=frame(f,[298 17 202 106],[-2 103],[-1.9 53],'Maximum probability (%)','Independent probability (%)');
xticks(a,0:20:100);yticks(a,0:10:50);
u=linspace(0,100,301);
h0=plot(a,u,u.^2/200,'-','Color',c.g,'LineWidth',1.1);
for j=1:2
 laws=["uniform","triangular"];z=p(p.builder=="record"&p.law==laws(j),:);assert(height(z)==30)
 hm(j)=series(a,50*(z.supremum_lower+z.supremum_upper),50*(z.product_lower+z.product_upper),c.hm(j,:),c.hh{j},'none',j==2,3.55);
end
key(a,[hm h0],{'Uniform','Triangular','Area bound'},'northwest',1,8.55);
for j=1:2
 a=frame(f,[94+(j-1)*254 178 151 108],[.033 165],[.42 5.58],'Loss probability (%)',c.hs{j});
 a.XScale='log';a.XMinorTick='off';xticks(a,[.05 .2 1 5 20 100]);xticklabels(a,{'0.05','0.2','1','5','20','100'});
 yticks(a,1:5);yticklabels(a,{'Full record','Informed 2048','Geometry 2048','Informed 128','Geometry 128'});
 a.XGrid='on';a.GridColor=[.865 .897 .92];
 t=p(p.hotspot==string(c.hs{j}) & p.beta_A==.5 & p.beta_B==1 & p.law=="uniform",:);assert(height(t)==5)
 for w=1:5
  me=["record","decision","geometry","decision","geometry"];k=[0 2048 2048 128 128];
  z=t(t.builder==me(w)&t.cells==k(w),:);assert(height(z)==1)
  A=100*[z.product_lower z.product_upper];B=100*[z.supremum_lower z.supremum_upper];
  plot(a,[mean(A) mean(B)],[w w],'-','Color',c.l,'LineWidth',1.8);
  if mean(B)<mean(A)*1.2,sz=7.7;else,sz=5.3;end
  f1=series(a,mean(B),w,c.r,'d','none',false,sz);
  f0=series(a,mean(A),w,c.n,'o','none',true,3.9);
 end
 above(f,a,[f0 f1],{'Independent','Maximum'},157,2,147+254*(j-1),8.75);
end
end
function weighting(f,root)
c=palette;dual(f,'ab',0);dual(f,'cd',165);
p=readtable(fullfile(root,'results','weight_assignment','weight_bounds.csv'),'TextType','string');
p=p(p.epsilon==0,:);assert(height(p)==90)
u=p(p.sign_permutation==0,:);assert(isequal(u.pair_id,[7;8;21;27]))
m=readtable(fullfile(root,'results','weight_assignment','weight_margins.csv'),'TextType','string');
s=ext(root,'scale_robustness/results/scale_sensitivity/scale_margins.csv');
t=readtable(fullfile(root,'results','weight_linked','linked_thresholds.csv'),'TextType','string');
assert(height(t)==2184 && isequal(s.pair_id,m.pair_id))
a=frame(f,[65 21 181 106],[-.047 .038],[.5 4.5],'Threshold contrast (%)','');
yticks(a,1:4);yticklabels(a,{'27, −0.5%','21, 0%','8, +0.5%','7, +0.5%'});
xticks(a,[-.04 -.02 0 .02]);xline(a,0,':','LineWidth',1.0,'Color',c.g);
xx=100*[u.lower,u.upper]./u.reference;assert(all(xx(:,1)<0&xx(:,2)>0))
for j=1:4
 plot(a,xx(j,:),[5-j 5-j],'-','LineWidth',1.35,'Color',c.g)
 for k=1:2
  plot(a,xx(j,k)*[1 1],[5-j-.10 5-j+.10],'-','LineWidth',1.15,'Color',c.g)
 end
end
marks=100*[u.primary_lower u.text_lower u.sheet_lower]./u.reference;
s1=series(a,marks(:,1),4:-1:1,c.n,'o','none',true,4.4);
s2=series(a,marks(:,2),(4:-1:1)+.245,c.r,'^','none',true,4.3);
s3=series(a,marks(:,3),(4:-1:1)-.245,c.t,'s','none',false,4.0);
above(f,a,[s1 s2 s3],{'Mean','Text','Sheet'},1,3,145,8.65);
a=frame(f,[303 21 196 106],[.2 30.8],[-.09 3.8],'Pair index','Loss of scale margin (0.001 pp)');
diff=100000*(s.epsilon_upper-m.amplitude_hi);
assert(all(diff>0 & diff<3.8))
for j=1:2
 i=(j-1)*15+(1:15);z=double(i);
 line(a,[z;z],[zeros(1,15);diff(i)'],'Color',.38*c.w+.62*c.hm(j,:),'LineWidth',.86)
 h(j)=series(a,z,diff(i),c.hm(j,:),c.hh{j},'none',true,4.0);
end
xticks(a,[1 5 10 15 20 25 30]);yticks(a,0:1:3)
above(f,a,h,c.hs,1,2,401,8.8);
a=frame(f,[48 186 198 108],[-.003 .105],[-1.4 31.5],'Scale amplitude (%)','Strict orders (of 30)');
ls1=stairs(a,[0;sort(s.upper_margin_pct);.102],[30;(29:-1:0)';0],'-','Color',c.n,'LineWidth',1.32);
jm=m.amplitude_hi;assert(sum(jm==0)==1 && sum(jm>.0005)==9);
ls2=stairs(a,[0;sort(100*jm(jm>0));.102],[29;(28:-1:0)';0],'--','Color',c.r,'LineWidth',1.25);
xticks(a,0:.025:.10);yticks(a,0:5:30)
key(a,[ls1 ls2],{'Mean','All assignments'},'northeast',1,8.55);
a=frame(f,[342 186 157 108],[277 402],[.45 4.55],'Strict decisions (of 546)','');
yticks(a,1:4);yticklabels(a,{'All assignments','Sheet','Text','Mean'});
xticks(a,[280 310 340 370 400]);a.XGrid='off';
labels=["average","text","workbook","permutation"];
for j=1:4
 sub=t(t.assignment==labels(j),:);assert(height(sub)==546)
 xx=[nnz(sub.combined_sign),nnz(sub.direct_sign)];
 plot(a,xx,[5-j 5-j],'-','Color',c.l,'LineWidth',1.7)
 hh1=series(a,xx(1),5-j,c.g,'o','none',false,4.5);
 hh2=series(a,xx(2),5-j,c.t,'s','none',true,4.4);
 ink(a,xx(1)-3.4,5-j,sprintf('%d',xx(1)),c.k,'right','middle');
 ink(a,xx(2)+3.4,5-j,sprintf('%d',xx(2)),c.k,'left','middle');
end
above(f,a,[hh1 hh2],{'Combined','Direct'},165,2,410,8.8);
end
