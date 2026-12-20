function plot_joint_information_scale(inputFile,out)
if nargin<1,inputFile=fullfile(fileparts(mfilename('fullpath')),'joint_information_scale.csv');end
if nargin<2,out=fileparts(inputFile);end
T=readtable(inputFile,'TextType','string');
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18.3 14.5]);
set(f,'PaperUnits','centimeters','PaperPosition',[0 0 18.3 14.5],'PaperSize',[18.3 14.5]);
positions=[.12 .575 .35 .35;.60 .575 .35 .35;.12 .145 .35 .35;.60 .145 .35 .35];
colors=[0 .447 .698;.835 .369 0;.22 .22 .22];
for panel=1:4
 ax=axes(f,'Position',positions(panel,:));hold(ax,'on');
 hotspot="TC1-18";if mod(panel,2)==0,hotspot="TC2-18";end
 cells=128;if panel>2,cells=2048;end
 yline(ax,0,'-','Color',[.2 .2 .2],'LineWidth',.6);
 n=0;
 for builder=["geometry","decision"]
  n=n+1;r=sortrows(T(T.hotspot==hotspot&T.cells==cells&T.builder==builder,:),'epsilon');
  mid=(r.lower_pct_DB+r.upper_pct_DB)/2;
  h(n)=errorbar(ax,r.epsilon_pct+(n-1.5)*.006,mid,mid-r.lower_pct_DB,r.upper_pct_DB-mid,'LineStyle','none','Color',colors(n,:),'LineWidth',1.2,'CapSize',6);
 end
 mid=(r.full_measure_lower_pct_DB+r.full_measure_upper_pct_DB)/2;
 h(3)=errorbar(ax,r.epsilon_pct,mid,mid-r.full_measure_lower_pct_DB,r.full_measure_upper_pct_DB-mid,'s','LineStyle','none','Color',colors(3,:),'MarkerFaceColor',colors(3,:),'MarkerSize',3,'LineWidth',1.1,'CapSize',4);
 set(ax,'XLim',[-.012,.112],'XTick',[0,.05,.1],'XTickLabel',{'0','0.05','0.10'},'FontName','Times New Roman','FontSize',9,'LineWidth',.6,'Box','off','YGrid','on','XGrid','off','GridAlpha',.12,'TickDir','out');
 text(ax,-.15,1.04,sprintf('(%c)',96+panel),'Units','normalized','FontName','Times New Roman','FontSize',11,'FontWeight','bold','VerticalAlignment','bottom');
 if mod(panel,2)==1,ylabel(ax,'Contrast / nominal reference damage (%)','FontName','Times New Roman','FontSize',9);end
 if panel>2,xlabel(ax,'Response-scale radius (%)','FontName','Times New Roman','FontSize',9);end
end
lg=legend(h,{'Geometry archive','Response-informed archive','Full cycle measure'},'Orientation','horizontal','FontName','Times New Roman','FontSize',8.5,'Box','off');
set(lg,'Units','normalized','Position',[.12,.015,.83,.035]);
set(findall(f,'Type','text'),'FontName','Times New Roman');
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'code'));
apply_legend_layout(f,'Fig_S8_joint_information_scale');
name=fullfile(out,'Fig_S8_joint_information_scale');
savefig(f,[name '.fig']);
exportgraphics(f,[name '.pdf'],'ContentType','vector');
print(f,[name '.svg'],'-dsvg','-painters');
print(f,[name '.emf'],'-dmeta','-painters');
exportgraphics(f,[name '.png'],'Resolution',220);
close(f);
end
