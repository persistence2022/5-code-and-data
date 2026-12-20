function report=apply_result_display_precision(f,figureID,dataRoot)
                                                                                        
if nargin<3,dataRoot=fileparts(fileparts(mfilename('fullpath')));end
id=lower(char(figureID));before=numericValues(f);changes={};
if contains(id,'fig02') || contains(id,'exact_counterexamples')
 pairs={'1.984375','1.9844';'2.375000','2.3750';'2.392956','2.3930';'+0.585176','+0.5852';'-37.005098','-37.0051'};
 for j=1:size(pairs,1),changes=[changes replaceText(f,pairs{j,1},pairs{j,2},1)];end            
elseif contains(id,'figs03') || contains(id,'solver_optimization')
 q=readtable(fullfile(dataRoot,'figures','data','FigS03_registered_comparison.csv'));
 values=1e15*[max(q.bound_difference_normalized),max(q.interval_difference_normalized),max(q.arg_witness_value_error_normalized)];
 a=axesWithYLabel(f,'Normalized discrepancy');h=findall(a,'Type','text');
 for j=1:3
  hit=[];for k=1:numel(h),if strcmp(h(k).Units,'data') && abs(h(k).Position(1)-j)<1e-7 && ~isempty(regexp(char(string(h(k).String)),'^[0-9.eE+-]+$','once')),hit=[hit k];end,end            
  assert(numel(hit)==1);o=char(string(h(hit).String));n=sprintf('%.4f',values(j));h(hit).String=n;changes{end+1}=struct('property','String','old',o,'new',n,'bar',j);            
 end
elseif contains(id,'figs05') || contains(id,'future_response')
 a=axesWithXLabel(f,'Numerical array payload');h=findall(a,'Type','text');bytes=[4344216 2088 696 5120 20480 81920];
 for j=1:6
  hit=[];for k=1:numel(h),if strcmp(h(k).Units,'data') && abs(h(k).Position(2)-j)<1e-7 && ~isempty(regexp(char(string(h(k).String)),'^[0-9.]+$','once')),hit=[hit k];end,end            
  assert(numel(hit)==1);o=char(string(h(hit).String));n=sprintf('%.4f',bytes(j)/1024);h(hit).String=n;changes{end+1}=struct('property','String','old',o,'new',n,'bar',j);            
 end
end
                                                                  
if contains(id,'fig07') || contains(id,'ideal_joint_control') || contains(id,'figs02') || contains(id,'conditional_interpretation') || contains(id,'figs04') || contains(id,'nearby_section_sensitivity')
 all=findall(f);properties={'String','XTickLabel','YTickLabel','ZTickLabel'};
 for k=1:numel(all)
  for p=1:numel(properties)
   prop=properties{p};if ~isprop(all(k),prop),continue;end;o=get(all(k),prop);
   if ~(ischar(o)||isstring(o)||iscellstr(o)),continue;end              
   v=string(o);if ~any(contains(v,';'),'all'),continue;end
   assert(~any(contains(v,'\;'),'all'),'Do not replace TeX spacing commands');
   n=replace(v,'exactly; aggregate','exactly. Aggregate');n=replace(n,';',',');
   if ischar(o),nn=char(n);elseif iscell(o),nn=cellstr(n);else,nn=n;end
   set(all(k),prop,nn);changes{end+1}=struct('property',prop,'old',{cellstr(v)},'new',{cellstr(n)});            
  end
 end
end
drawnow;after=numericValues(f);
assert(isequaln(before,after),'Scientific values or axes positions changed');
report=struct('figure_id',figureID,'changes',{changes},'changed_object_count',numel(changes),'numeric_and_axes_coordinates_equal',true,'numeric_object_count',numel(before));
end
function changes=replaceText(f,old,new,required)
h=findall(f,'-property','String');changes={};n=0;
for k=1:numel(h)
 o=h(k).String;if ~(ischar(o)||isstring(o)||iscellstr(o)),continue;end              
 v=string(o);if ~any(contains(v,old),'all'),continue;end
 changed=replace(v,old,new);if ischar(o),z=char(changed);elseif iscell(o),z=cellstr(changed);else,z=changed;end
 h(k).String=z;n=n+1;changes{end+1}=struct('property','String','old',{cellstr(v)},'new',{cellstr(changed)});            
end
if n==0
 already=0;for k=1:numel(h),o=h(k).String;if ischar(o)||isstring(o)||iscellstr(o),already=already+any(contains(string(o),new),'all');end,end              
 assert(already==required,'Expected existing target label %s',new);
else,assert(n==required,'Expected %d text matches for %s, got %d',required,old,n);end
end
function a=axesWithYLabel(f,s)
a=findall(f,'Type','axes');a=a(arrayfun(@(x)contains(strjoin(string(x.YLabel.String),' '),s),a));assert(numel(a)==1);
end
function a=axesWithXLabel(f,s)
a=findall(f,'Type','axes');a=a(arrayfun(@(x)contains(strjoin(string(x.XLabel.String),' '),s),a));assert(numel(a)==1);
end
function x=numericValues(f)
h=findall(f);x={};pn={'XData','YData','ZData','CData','Vertices','Faces','SizeData','XNegativeDelta','XPositiveDelta','YNegativeDelta','YPositiveDelta','UData','VData','WData','AlphaData','BaseValue','BarWidth','BinEdges','BinCounts','Values','XLim','YLim','ZLim','CLim','XScale','YScale','ZScale','XDir','YDir','ZDir'};
for i=1:numel(h)
 if isgraphics(h(i),'text'),continue;end;r=struct('class',class(h(i)));n=0;
 for j=1:numel(pn),if isprop(h(i),pn{j}),r.(pn{j})=get(h(i),pn{j});n=n+1;end,end
                                                                         
                                                                       
 if isgraphics(h(i),'axes'),r.Position=h(i).Position;r.XTick=h(i).XTick;r.YTick=h(i).YTick;end
 if n>0,x{end+1}=r;end            
end
end
