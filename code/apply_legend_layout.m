function report=apply_legend_layout(f,stem)
ax=findall(f,'Type','axes');
for k=1:numel(ax)
 label=get(ax(k),'XLabel');value=string(get(label,'String'));
 if any(contains(value,'payload')) && any(contains(value,'G'))
  set(label,'String','Archive payload (KiB)','Interpreter','none');
 end
end
for k=1:numel(ax)
 for p={'XLim','YLim','ZLim','CLim','XTick','YTick','ZTick','XTickLabel','YTickLabel','ZTickLabel'}
  set(ax(k),p{1},get(ax(k),p{1}));
 end
end
before=scientific_values(f);beforehash=digest(before);beforelayout=layout_record(f);
if isappdata(f,'PublicationLegendLayout')
 report=struct('figure',stem,'matlab',version,'data_object_count',numel(before),'data_sha256_before',beforehash,'data_sha256_after',beforehash,'scientific_values_equal',true,'before',{beforelayout},'after',{beforelayout},'image_objects',numel(findall(f,'Type','image')),'already_styled',true);return
end
font=findall(f,'-property','FontName');set(font,'FontName','Times New Roman');
set(f,'Renderer','painters','InvertHardcopy','off');
switch stem
 case 'Fig02_exact_counterexamples'
  boxes=findall(f,'Type','textboxshape');
  for k=1:numel(boxes)
   if contains(join_text(boxes(k).String),'Delta')
    p=boxes(k).Position;target=ax(arrayfun(@(a)a.Position(3)<.2 && abs(a.Position(1)-(p(1)+.01))<.04,ax));
    assert(numel(target)==1);q=target.Position;boxes(k).Position=[q(1)+.03*q(3),q(2)+.30*q(4),.94*q(3),.15*q(4)];
   end
  end
  a=panel(f,'c');t=findall(a,'Type','text');
  for k=1:numel(t),if strcmp(join_text(t(k).String),'knee minimum'),set(t(k),'Units','normalized','Position',[.05 .88 0],'VerticalAlignment','top');end,end
 case 'Fig03_decision_budget'
  old=findall(f,'Type','legend');ref=flipud(old(1).PlotChildren(:));names={'Separate damage','Standard gradient','Shared derivative','Boundary extrema'};
  if ~strcmp(ref(1).DisplayName,names{1}),ref=flipud(ref);end
  colors=arrayfun(@(h){h.Color},ref);delete(old);
  for letter='abcd'
   a=panel(f,letter);p=a.Position;if any(letter=='ab'),p(2)=.575;else,p(2)=.135;end;p(4)=.29;a.Position=p;
   hh=gobjects(1,4);
   for j=1:4
    candidates=findall(a,'-property','Color');candidates=candidates(arrayfun(@(h)(isgraphics(h,'line')||isa(h,'matlab.graphics.chart.primitive.ErrorBar'))&&isequal(h.Color,colors{j}),candidates));
    if numel(candidates)>1,candidates=candidates(arrayfun(@(h)~strcmp(h.LineStyle,':'),candidates));end
    assert(~isempty(candidates));hh(j)=candidates(end);
   end
   above(a,hh,names,2,.075);
  end
 case 'Fig04_original_archive'
  for letter='ab',a=panel(f,letter);p=a.Position;p(2)=.617;a.Position=p;end
 case 'Fig05_cost_and_known_family'
  for letter='bf'
   a=panel(f,letter);h=flipud(findall(a,'Type','line'));loc='northeast';if letter=='f',loc='southwest';end;inside(a,h,{'TC1','TC2'},loc,1);
  end
 case 'Fig06_external_response_transfer'
  for letter='ab',a=panel(f,letter);h=named(a,{'Source prefix','33-knot monotone fit','65-knot monotone fit'});inside(a,h,{'Source prefix','33-knot fit','65-knot fit'},'southeast',1);end
  for letter='cd',a=panel(f,letter);l=legend(a);l.Location='northeast';if letter=='d',l.Location='northwest';end;style_legend(l);end
 case 'Fig07_ideal_joint_control'
  for letter='ab',a=panel(f,letter);p=a.Position;p(2)=.34;p(4)=.43;a.Position=p;end
  a=panel(f,'a');l=legend(a);l.Location='northwest';style_legend(l);
  a=panel(f,'b');h=named(a,{'Separate','Edge extrema','Direct reference'});above(a,h,{'Separate','Edge extrema','Direct reference'},1,.145);
 case 'Fig08_direct_threshold_decisions'
  delete(findall(f,'Type','legend'));
  names={'Geometry: combined','Geometry: direct','Response-informed: combined','Response-informed: direct'};
  for letter='abcdef'
   a=panel(f,letter);p=a.Position;if any(letter=='abc'),p(2)=.565;else,p(2)=.105;end;p(4)=.255;a.Position=p;
   h=flipud(findall(a,'Type','line'));assert(numel(h)==4);above(a,h,names,1,.125);
  end
 case 'Fig09_load_interval_attribution'
  delete(findall(f,'Type','legend'));
  for letter='ef'
   a=panel(f,letter);bars=flipud(findall(a,'Type','bar'));lines=findall(a,'Type','line');lines=lines(arrayfun(@(h)strcmp(h.LineStyle,'-'),lines));assert(numel(lines)==1&&numel(bars)==2);
   loc='northwest';if letter=='f',loc='southwest';end
   inside(a,[bars;lines],{'Positive','Negative','Cumulative sum'},loc,1);
  end
 case 'Fig10_preload_competition_family'
  delete(findall(f,'Type','legend'));
  for letter='ab'
   a=panel(f,letter);bars=flipud(findall(a,'Type','bar'));lines=findall(a,'Type','line');assert(numel(bars)==2&&numel(lines)==1);
   loc='southwest';if letter=='b',loc='northwest';end
   inside(a,[bars;lines],{'Positive','Negative','Net change'},loc,1);
  end
  for letter='cd',a=panel(f,letter);bars=flipud(findall(a,'Type','bar'));above(a,bars,{'Positive','Negative','Zero'},3,.045);end
 case 'Fig11_interval_contribution_maps'
  delete(findall(f,'Type','legend'));
  for letter='cd'
   a=panel(f,letter);h=flipud(findall(a,'Type','line'));names=arrayfun(@(q)q.DisplayName,h,'UniformOutput',false);loc='southwest';if letter=='d',loc='northwest';end;inside(a,h,names,loc,2);
  end
 case 'FigS01_numerical_validation'
  for letter='ab',a=panel(f,letter);p=a.Position;p(2)=.16;p(4)=.60;a.Position=p;end
  a=panel(f,'b');h=named(a,{'Naive subtraction','Stable reference','Original threshold'});above(a,h,{'Naive subtraction','Stable reference','Original threshold'},2,.15);
 case 'FigS02_conditional_interpretation'
  a=panel(f,'b');bars=flipud(findall(a,'Type','bar'));lines=findall(a,'Type','line');inside(a,[bars;lines],{'Positive','Negative','Net change'},'northeast',1);
  for letter='cd'
   a=panel(f,letter);h=findall(a,'Type','line');h=h(arrayfun(@(q)startsWith(q.DisplayName,'\beta'),h));h=flipud(h);names=arrayfun(@(q)q.DisplayName,h,'UniformOutput',false);inside(a,h,names,'southeast',2);
  end
 case 'FigS03_solver_optimization'
  a=panel(f,'a');h=findall(a,'Type','line');hh=gobjects(2,1);m={'o','square'};
  for j=1:2,c=h(arrayfun(@(q)strcmp(q.Marker,m{j}),h));assert(~isempty(c));hh(j)=c(end);end
  inside(a,hh,{'TC1-18','TC2-18'},'northeast',1);
 case 'FigS04_nearby_section_sensitivity'
  a=panel(f,'b');p=a.Position;p(4)=.26;a.Position=p;h=named(a,{'TC1: 11.5 m','TC1: 11.7 m','TC2: 11.5 m','TC2: 11.7 m'});above(a,h,{'TC1: 11.5 m','TC1: 11.7 m','TC2: 11.5 m','TC2: 11.7 m'},2,.08);
  a=panel(f,'d');h=flipud(findall(a,'Type','line'));inside(a,h,{'TC1-18','TC2-18'},'southeast',1);
 case 'FigS05_future_response_updates'
 case 'FigS06_independent_extrema'
 case 'FigS07_scale_robustness'
  a=panel(f,'a');h=named(a,{'TC1-18','TC2-18'});inside(a,h,{'TC1-18','TC2-18'},'southwest',2);
  for letter='cd',a=panel(f,letter);h=flipud(findall(a,'Type','line'));loc='northwest';if letter=='d',loc='southwest';end;inside(a,h,{'Lower endpoint','Upper endpoint'},loc,1);end
 case 'Fig_S8_joint_information_scale'
  delete(findall(f,'Type','legend'));
  for letter='abcd'
   a=panel(f,letter);p=a.Position;if any(letter=='ab'),p(2)=.58;else,p(2)=.12;end;p(4)=.29;a.Position=p;
   h=flipud(findall(a,'Type','errorbar'));assert(numel(h)==3);above(a,h,{'Geometry archive','Response-informed archive','Full cycle measure'},1,.09);
   t=findall(a,'Type','text');for j=1:numel(t),if strcmp(join_text(t(j).String),['(' letter ')']),set(t(j),'Units','normalized','Position',[0 1.04 0],'HorizontalAlignment','left');end,end
   if any(letter=='ac'),a.YLabel.String='Damage contrast / nominal reference damage (%)';end
  end
 otherwise
  error('Unknown quantitative figure: %s',stem);
end
legends=findall(f,'Type','legend');for k=1:numel(legends),style_legend(legends(k));end
drawnow;after=scientific_values(f);assert(isequaln(before,after),'Scientific arrays, axes limits or ticks changed in %s',stem);
assert(isempty(findall(f,'Type','image')),'Raster image object in quantitative native source %s',stem);
report=struct('figure',stem,'matlab',version,'data_object_count',numel(before),'data_sha256_before',beforehash,'data_sha256_after',digest(after),'scientific_values_equal',true,'before',{beforelayout},'after',{layout_record(f)},'image_objects',0);
setappdata(f,'PublicationLegendLayout',true);
end
function a=panel(f,label)
all=findall(f,'Type','axes');a=gobjects(0);
for k=1:numel(all)
 t=join_text(all(k).Title.String);if strcmp(t,['(' label ')']),a=all(k);return;end
 ts=findall(all(k),'Type','text');if any(arrayfun(@(q)strcmp(join_text(q.String),['(' label ')']),ts)),a=all(k);return;end
end
assert(~isempty(a),'Missing panel %s',label);
end
function h=named(a,names)
all=findall(a,'-property','DisplayName');h=gobjects(numel(names),1);
for k=1:numel(names),q=all(arrayfun(@(x)strcmp(x.DisplayName,names{k}),all));assert(numel(q)==1);h(k)=q;end
end
function l=inside(a,h,names,loc,cols)
if isnumeric(loc),temp=loc;loc=cols;cols=temp;end
position=a.Position;l=legend(a,h,names,'Location',loc,'NumColumns',cols);style_legend(l);if ~isa(a.Parent,'matlab.graphics.layout.TiledChartLayout'),a.Position=position;end;drawnow;
end
function l=above(a,h,names,cols,height)
p=a.Position;l=legend(a,h,names,'NumColumns',cols);style_legend(l);l.Units='normalized';l.Location='none';drawnow;
q=l.Position;q(1)=p(1)+(p(3)-q(3))/2;q(2)=p(2)+p(4)+.018;
if q(4)>height,warning('Legend taller than allocation: %s',join_text(names));end
l.Position=q;a.Position=p;
if ~isempty(a.Title.String),a.Title.Position=[-.12 1.025 0];end
end
function style_legend(l)
l.FontName='Times New Roman';l.FontSize=8.3;l.Box='off';l.AutoUpdate='off';l.ItemTokenSize=[17 10];
end
function s=join_text(x)
if iscell(x),s=strjoin(x,' | ');elseif isstring(x),s=strjoin(cellstr(x),' | ');else,s=x;end
end
function x=scientific_values(f)
ax=findall(f,'Type','axes');x={};
data={'XData','YData','ZData','CData','Vertices','Faces','SizeData','AlphaData','XNegativeDelta','XPositiveDelta','YNegativeDelta','YPositiveDelta','UData','VData','WData','BaseValue','BarWidth','BinEdges','BinCounts','Values','Value','LevelList'};
axesprops={'XLim','YLim','ZLim','CLim','XScale','YScale','ZScale','XDir','YDir','ZDir','XTick','YTick','ZTick','XTickLabel','YTickLabel','ZTickLabel'};
for k=1:numel(ax)
 a=ax(k);r=struct('class',class(a));for j=1:numel(axesprops),r.(axesprops{j})=a.(axesprops{j});end;x{end+1}=r;
 h=findall(a);for i=1:numel(h)
  if isgraphics(h(i),'text')||isgraphics(h(i),'axes'),continue;end
  r=struct('class',class(h(i)));n=0;
  for j=1:numel(data),if isprop(h(i),data{j}),r.(data{j})=h(i).(data{j});n=n+1;end,end
  if n>0,x{end+1}=r;end
 end
end
end
function h=digest(x)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(getByteStreamFromArray(x));h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function r=layout_record(f)
r={};l=findall(f,'Type','legend');for k=1:numel(l),r{end+1}=struct('type','legend','strings',{l(k).String},'position',l(k).Position,'location',l(k).Location,'fontsize',l(k).FontSize);end
t=findall(f,'Type','textboxshape');for k=1:numel(t),r{end+1}=struct('type','annotation','strings',{t(k).String},'position',t(k).Position);end
end
