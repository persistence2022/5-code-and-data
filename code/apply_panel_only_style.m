function report = apply_panel_only_style(f, stem)
                                                                              
                                                                           
                                                                               
                                                                         
                                                                   
arguments
 f (1,1) matlab.ui.Figure
 stem (1,:) char
end
[~,stem]=fileparts(stem);
switch stem
 case 'Future_Response',stem='FigS05_future_response_updates';
 case 'Independent_Extrema_Diagnostics',stem='FigS06_independent_extrema';
 case 'Scale_Robustness',stem='FigS07_scale_robustness';
 case 'Fig05_computational_scope_and_robustness',stem='Fig05_cost_and_known_family';
end
if isappdata(f,'PublicationPanelOnlyStyle')
 report=struct('name',stem,'already_styled',true,'data_sha256_after',digest(capture(f)));report.legend_layout=apply_legend_layout(f,stem);return
end
assert(~strcmp(stem,'Fig01_workflow') && ~contains(lower(stem),'graphical_abstract'),...
 'Figure 1 and the graphical abstract are excluded from this style.');
set(f,'Renderer','painters','InvertHardcopy','off');drawnow;
                                                                              
                                                                             
for aa=findall(f,'Type','axes')'
 for pn={'XLim','YLim','ZLim','CLim','XTick','YTick','ZTick'}
  if isprop(aa,pn{1}),set(aa,pn{1},get(aa,pn{1}));end
 end
end
before=capture(f);beforehash=digest(before);
 ax=findall(f,'Type','axes'); panels={}; removed={}; retained={};
 originalFigureUnits=f.Units;originalPosition=f.Position;
 set(f,'Units','centimeters'); fp=f.Position; oldsize=fp(3:4);
                                                                               
                                                          
 targetHeight=oldsize(2)*0.94;
 if strcmp(stem,'Fig09_load_interval_attribution'),targetHeight=16.6;end
 if strcmp(stem,'FigS03_solver_optimization'),targetHeight=12.9;end
 set(f,'Position',[1 1 18 targetHeight]);
                                                                      
 for j=1:numel(ax)
  a=ax(j); oldtitle=a.Title.String; flat=joinstring(oldtitle); oldpos=a.Position;
  marker=''; markerObject=[];
  ts=findall(a,'Type','text');
  for q=1:numel(ts)
   st=joinstring(ts(q).String);
   if ~isempty(regexp(st,'^\([a-z]\)$','once')) && ts(q)~=a.Title
    marker=st;markerObject=ts(q);break
   end
  end
  if isempty(marker)
   token=regexp(flat,'^(\([a-z]\))\s+','tokens','once');
   if ~isempty(token),marker=token{1};end
  end
                                                                             
  if isempty(marker) && strcmp(stem,'FigS04_nearby_section_sensitivity')
   for q=1:numel(ts)
    if strcmp(joinstring(ts(q).String),'(a) Source roles and nearby-section control')
     marker='(a)';markerObject=ts(q);flat=joinstring(ts(q).String);break
    end
   end
  end
  if isempty(marker)
                                                                            
   if startsWith(flat,'Masses ')
                                                                           
    a.Title.String='';
    text(a,.5,1.015,flat,'Units','normalized','HorizontalAlignment','center',...
       'VerticalAlignment','bottom','FontName','Times New Roman','FontSize',8.8,...
       'FontWeight','normal','Interpreter','none','Tag','ScientificMassCondition');
    retained{end+1}=struct('text',flat,'role','mass condition retained above native box axes');
   end
   continue
  end
  if ~isempty(markerObject),delete(markerObject);end
                                                                            
  preserveCondition=startsWith(flat,'Masses ') || contains(flat,'tau =');
  if preserveCondition
   retained{end+1}=struct('panel',marker,'text',flat,'role','quantitative condition');
   a.Title.String='';
   if startsWith(flat,'Masses ')
    text(a,.5,1.015,flat,'Units','normalized','HorizontalAlignment','center',...
     'VerticalAlignment','bottom','FontName','Times New Roman','FontSize',8.8,...
     'FontWeight','normal','Interpreter','tex','Tag','ScientificMassCondition');
   else
    text(a,.5,.98,flat,'Units','normalized','HorizontalAlignment','center',...
     'VerticalAlignment','top','FontName','Times New Roman','FontSize',8.5,...
     'FontWeight','normal','Interpreter','tex','Tag','ScientificThresholdCondition');
   end
  elseif ~isempty(flat)
   removed{end+1}=struct('panel',marker,'text',flat,'kind','descriptive subplot title');
  end
  a.Title.String=marker;a.Title.FontName='Times New Roman';a.Title.FontSize=11.5;
  a.Title.FontWeight='bold';a.Title.Interpreter='none';a.Title.Units='normalized';
  a.Title.Position=[0 1.02 0];a.Title.HorizontalAlignment='left';a.Title.VerticalAlignment='bottom';
                                                                             
                                                                       
  if strcmp(stem,'Fig02_exact_counterexamples') && strcmp(marker,'(d)')
   a.Title.Position=[0 1.18 0];
  end
  if strcmp(a.Visible,'off')
   a.Title.String='';
   text(a,0,1.02,marker,'Units','normalized','FontName','Times New Roman',...
    'FontSize',11.5,'FontWeight','bold','Interpreter','none','Clipping','off',...
    'VerticalAlignment','bottom','HorizontalAlignment','left','Tag','PanelLetter');
  end
  panels{end+1}=struct('label',marker,'source_title',oldtitle,'source_axes_position',oldpos);
 end
 boxes=findall(f,'Type','textboxshape');
 for j=1:numel(boxes)
  st=joinstring(boxes(j).String);
  if strcmp(st,'Direct threshold decisions under common mass/support information')
   removed{end+1}=struct('panel','overall','text',st,'kind','overall figure title');delete(boxes(j));
  elseif startsWith(st,'Both states excluded from construction:')
   removed{end+1}=struct('panel','row description','text',st,'kind','caption-duplicated explanatory annotation');delete(boxes(j));
  elseif startsWith(st,'Exact load-interval attribution:')
   removed{end+1}=struct('panel','overall','text',st,'kind','caption-duplicated formula banner');delete(boxes(j));
  elseif startsWith(st,'(c) Closed-joint control,')
   ss=boxes(j).String;if ischar(ss),ss={ss};end
   ss{1}=strrep(ss{1},'(c) Closed-joint control, ','');boxes(j).String=ss;
   removed{end+1}=struct('panel','(c)','text','Closed-joint control','kind','descriptive subplot title');
   boxes(j).Position=[.105 .055 .855 .13];
   annotation(f,'textbox',[.045 .142 .05 .04],'String','(c)','LineStyle','none',...
    'FontName','Times New Roman','FontSize',11.5,'FontWeight','bold',...
    'Interpreter','none','Margin',0,'VerticalAlignment','top','Tag','PanelLetter');
   panels{end+1}=struct('label','(c)','source_title','Closed-joint control',...
    'source_axes_position',[]);
   retained{end+1}=struct('text',{ss},'role','closed-joint formula, load domain and exact controls');
  elseif contains(st,'Delta =')
   retained{end+1}=struct('text',st,'role','exact mass-example functional result');
  elseif ~isempty(st)
   removed{end+1}=struct('panel','overall','text',st,'kind','caption-duplicated explanatory footer');delete(boxes(j));
  end
 end
 if any(strcmp(stem,{'Fig09_load_interval_attribution','FigS02_conditional_interpretation'}))
  ll=findall(f,'Type','legend');
  for j=1:numel(ll)
   ll(j).Units='normalized';pp=ll(j).Position;pp(2)=pp(2)-.025;ll(j).Position=pp;
  end
 elseif strcmp(stem,'FigS04_nearby_section_sensitivity')
  ht=findall(f,'Type','text');
  for j=1:numel(ht)
   if strcmp(joinstring(ht(j).String),'MY loading and PRELOAD response roles are distinct.')
    removed{end+1}=struct('panel','(a)','text',joinstring(ht(j).String),'kind','caption-duplicated explanation');delete(ht(j));
   end
  end
 end
                                                                           
                                                                             
 if strcmp(stem,'Fig03_decision_budget')
  for j=1:numel(ax),p=ax(j).Position;if p(2)>.5,p(2)=.615;else,p(2)=.235;end;p(4)=.29;ax(j).Position=p;end
 elseif strcmp(stem,'Fig04_original_archive')
  for j=1:numel(ax),p=ax(j).Position;if p(2)>.5,p(2)=.59;else,p(2)=.17;end;p(4)=.30;ax(j).Position=p;end
 elseif strcmp(stem,'Fig08_direct_threshold_decisions')
  for j=1:numel(ax),p=ax(j).Position;if p(2)>.5,p(2)=.61;else,p(2)=.225;end;p(4)=.29;ax(j).Position=p;end
 elseif strcmp(stem,'Fig09_load_interval_attribution')
  for j=1:numel(ax),p=ax(j).Position;if p(2)>.6,p(2)=.73;elseif p(2)>.35,p(2)=.45;else,p(2)=.17;end;p(4)=.21;ax(j).Position=p;end
 end
 bottomCrop=0;
 if isempty(findall(f,'Type','tiledlayout')) && isempty(findall(f,'-isa','matlab.graphics.layout.TiledChartLayout'))
  switch stem
   case 'Fig02_exact_counterexamples',bottomCrop=.03;
   case 'Fig04_original_archive',bottomCrop=.02;
   case 'FigS01_numerical_validation',bottomCrop=.10;
   case {'FigS02_conditional_interpretation','FigS04_nearby_section_sensitivity'},bottomCrop=.07;
   case 'Fig07_ideal_joint_control',bottomCrop=0;
   otherwise,bottomCrop=.04;
  end
  hs=[findall(f,'Type','axes');findall(f,'Type','legend');findall(f,'Type','textboxshape')];
  for j=1:numel(hs)
   oldunits=hs(j).Units;hs(j).Units='normalized';pp=hs(j).Position;
   pp(2)=(pp(2)-bottomCrop)/(1-bottomCrop);pp(4)=pp(4)/(1-bottomCrop);
   hs(j).Position=pp;hs(j).Units=oldunits;
  end
  targetHeight=targetHeight*(1-bottomCrop);f.Position=[1 1 18 targetHeight];
 end
 set(f,'PaperUnits','centimeters','PaperPositionMode','manual','PaperSize',[18 targetHeight],...
  'PaperPosition',[0 0 18 targetHeight],'Name','','FileName','');drawnow;
 if strcmp(stem,'FigS04_nearby_section_sensitivity')
                                                                            
  ll=findall(f,'Type','legend');
  for j=1:numel(ll)
   if isequal(ll(j).String,{'TC1-18','TC2-18'}) || isequal(ll(j).String,{'TC1-18';'TC2-18'})
    ll(j).Units='normalized';pp=ll(j).Position;pp(1)=.297;pp(2)=.284;
    ll(j).Position=pp;
   end
  end
 end
 drawnow;
 after=capture(f);assert(isequaln(before,after),'Scientific data or axes changed: %s',stem);
 assert(isempty(findall(f,'Type','image')),'Unexpected raster image object: %s',stem);
report=struct('name',stem,'panel_mapping',{panels},'removed_titles',{removed},...
 'retained_scientific_annotations',{retained},'original_figure_units',originalFigureUnits,...
 'original_figure_position',originalPosition,'original_size_cm',oldsize,...
 'final_size_cm',[18 targetHeight],'bottom_canvas_fraction_removed',bottomCrop,...
 'panel_style',struct('font','Times New Roman','size_pt',11.5,'weight','bold','placement','top-left'),...
 'data_object_count',numel(before),'scientific_data_and_axis_properties_unchanged',true,...
 'data_sha256_before',beforehash,'data_sha256_after',digest(after),'image_objects',0,...
 'matlab',version,'export_renderer','painters');
                                                                    
                                                                           
setappdata(f,'PublicationPanelOnlyStyle',true);
report.legend_layout=apply_legend_layout(f,stem);
end
function s=joinstring(x)
if iscell(x),s=strjoin(x,' | ');elseif isstring(x),s=strjoin(cellstr(x),' | ');else,s=x;end
end
function x=capture(f)
h=findall(f);x={};
props={'XData','YData','ZData','CData','Vertices','Faces','SizeData',...
 'XLim','YLim','ZLim','CLim','XScale','YScale','ZScale','XDir','YDir','ZDir',...
 'XTick','YTick','ZTick','XTickLabel','YTickLabel','ZTickLabel'};
for i=1:numel(h)
 if isgraphics(h(i),'text'),continue;end
 v=struct('class',class(h(i))); n=0;
 for j=1:numel(props)
  if isprop(h(i),props{j}),v.(props{j})=get(h(i),props{j});n=n+1;end
 end
 if n>0,x{end+1}=v;end
end
end
function h=digest(x)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(getByteStreamFromArray(x));
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

