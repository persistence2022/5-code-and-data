function future_response_figure(runId,sourceRunId)
if nargin<2,sourceRunId='response_updates';end
ext=fileparts(mfilename('fullpath'));root=fileparts(fileparts(ext));addpath(fullfile(root,'code'));
out=fullfile(ext,'results',runId);assert(~isfolder(out));mkdir(out);source=fullfile(ext,'results',sourceRunId);
P=readtable(fullfile(source,'point_results.csv'),'TextType','string');T=readtable(fullfile(source,'query_results.csv'),'TextType','string');z=load(fullfile(source,'response_suite.mat'));C=z.C;
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultLegendFontName','Times New Roman','defaultTextInterpreter','tex','defaultLegendInterpreter','tex','defaultAxesFontSize',9,'defaultAxesLineWidth',.8,'defaultLineLineWidth',1.4);
f=figure('Color','w','Units','inches','Position',[1 1 6.77 5.7],'Visible','off');tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
navy=[.12 .28 .49];teal=[.03 .52 .50];orange=[.80 .33 .12];gray=[.5 .5 .5];
ax=nexttile(tl);hold(ax,'on');names=["shift_p05","stiffness_p20","combined_p"];colors=[navy;teal;orange];mechanism=table;
for k=1:3
 c=C(find([C.hotspot]=="TC1-18" & [C.scenario]==names(k),1));B=c.B;x=linspace(B.x(1),B.x(end),401)';t=(x-B.x(1))/(B.x(end)-B.x(1));v=(interp1(c.A.x,c.A.y,x)-interp1(B.x,B.y,x))/(B.y(end)-B.y(1));plot(ax,t,v,'Color',colors(k,:));
 mechanism=futureAppendTable(mechanism,table(repmat(names(k),numel(t),1),t,v,'VariableNames',{'scenario','normalized_load','normalized_response_change'}));
end
yline(ax,0,':','Color',gray);xlim(ax,[0 1]);xlabel(ax,'Normalized applied load');ylabel(ax,'Response change / stress span');title(ax,'(a) Monotone update mechanisms','FontWeight','normal');legend(ax,{'Shift \delta=+0.05','Local slope \kappa=1.2','Both updates'},'Location','northwest','FontSize',8,'Box','off');grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');new=P(~P.is_control,:);labels={'-0.10','-0.05','+0.05','+0.10','0.8','1.2','minus','plus'};
for h=1:2
 rows=new(new.hotspot=="TC"+h+"-18",:);if h==1,col=navy;offset=-.10;mark='o';else,col=teal;offset=.10;mark='s';end
 plot(ax,(1:8)+offset,abs(rows.K2_contrast_error_pp),mark,'Color',col,'MarkerFaceColor',col,'LineStyle','none','MarkerSize',5);
end
plot(ax,1:8,max(reshape(abs(new.rebuilt_contrast_error_pp),8,2),[],2),'x','Color',orange,'LineStyle','none','MarkerSize',5);yline(ax,0,':','Color',gray);xticks(ax,1:8);xticklabels(ax,string(1:8));xlim(ax,[.4 8.6]);ylim(ax,[-.06 2.03]);ylabel(ax,'Absolute contrast error (pp)');xlabel(ax,'Prescribed update index');title(ax,'(b) Point-rule accuracy','FontWeight','normal');legend(ax,{'Fixed K2, TC1','Fixed K2, TC2','Rebuilt (maximum)'},'Location','northwest','Box','off','FontSize',8);grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');counts=struct([]);budgets=[128 512 2048];builders=["geometry","decision"];
for b=1:2
 vals=zeros(1,3);for j=1:3,m=~T.is_control & T.builder==builders(b)&T.cells==budgets(j);vals(j)=sum(T.resolved(m));counts=future_append(counts,struct('builder',builders(b),'cells',budgets(j),'mass_support_KiB',budgets(j)*40/1024,'new_tasks',sum(m),'resolved',vals(j)));end
 if b==1,col=navy;mark='o';else,col=teal;mark='s';end
 plot(ax,budgets*40/1024,vals,['-' mark],'Color',col,'MarkerFaceColor',col);
end
yline(ax,48,'--','K2: 48/48 point signs correct','Color',gray,'LabelHorizontalAlignment','left','FontSize',8);set(ax,'XScale','log');xticks(ax,budgets*40/1024);xticklabels(ax,{'5','20','80'});ylim(ax,[30 51]);yticks(ax,[32 36 40 44 48]);xlabel(ax,'Retained mass/support payload (KiB)');ylabel(ax,'Resolved signs / 48');title(ax,'(c) Frozen-archive decisions','FontWeight','normal');legend(ax,{'Geometry','Response-informed'},'Location','southeast','Box','off','FontSize',8);grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');storage=table(["Full rows";"Fixed K2";"Rebuilt finite suite";"128 cells";"512 cells";"2048 cells"],[4344216;2088;696;5120;20480;81920], 'VariableNames',{'representation','bytes'});
barh(ax,1:6,storage.bytes/1024,.62,'FaceColor',navy,'EdgeColor','none');set(ax,'XScale','log','YDir','reverse');yticks(ax,1:6);yticklabels(ax,storage.representation);xlim(ax,[.35 60000]);xticks(ax,[1 10 100 1000]);xlabel(ax,'Numerical array payload (KiB, logarithmic)');title(ax,'(d) Retained numerical payload','FontWeight','normal');
for j=1:6,text(ax,storage.bytes(j)/1024*1.16,j,sprintf('%.4f',storage.bytes(j)/1024),'FontSize',8,'VerticalAlignment','middle');end
text(ax,.45,6.75,'Refitting needs full rows + new responses.','FontSize',8,'VerticalAlignment','top');ylim(ax,[.4 7.6]);grid(ax,'on');
set(findall(f,'-property','FontName'),'FontName','Times New Roman'); for aa=findall(f,'Type','axes')', aa.XLabel.FontSize=9; aa.YLabel.FontSize=9; aa.Title.FontSize=9.5; end; drawnow;apply_panel_only_style(f,'Future_Response');savefig(f,fullfile(out,'Future_Response.fig'));exportgraphics(f,fullfile(out,'Future_Response.pdf'),'ContentType','vector');print(f,fullfile(out,'Future_Response.svg'),'-dsvg','-painters');exportgraphics(f,fullfile(out,'Future_Response.png'),'Resolution',180);close(f);
writetable(mechanism,fullfile(out,'panel_a_update_mechanisms.csv'));writetable(new,fullfile(out,'panel_b_point_errors.csv'));writetable(struct2table(counts),fullfile(out,'panel_c_decision_counts.csv'));writetable(storage,fullfile(out,'panel_d_storage.csv'));
write_json(fullfile(out,'summary.json'),struct('passed',true,'source_run',sourceRunId,'vector_outputs',{{'Future_Response.pdf','Future_Response.svg'}},'font','Times New Roman','native','Future_Response.fig','all_new_cases_in_accuracy_panel',height(new)));
end
function t=futureAppendTable(t,b)
if isempty(t),t=b;else,t=[t;b];end
end
