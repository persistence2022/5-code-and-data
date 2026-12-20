function make_independent_figures(runId,figureTag)
if nargin<2,figureTag='figures';end
here=fileparts(mfilename('fullpath'));run=fullfile(here,'runs',runId);s=load(fullfile(run,'results.mat'));
T=struct2table(s.rows);out=fullfile(run,figureTag);assert(~isfolder(out),'Figure directory exists; preserve it.');mkdir(out);
copyfile(mfilename('fullpath')+".m",fullfile(out,'make_independent_figures.m'));
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',10,'defaultTextFontSize',10,'defaultAxesLineWidth',.7,'defaultLineLineWidth',1.25);
teal=[0 .40 .48];orange=[.82 .32 .10];purple=[.44 .25 .58];grey=[.45 .45 .45];
gap=max(T.min_gap_normalized,T.max_gap_normalized);err=T.incumbent_error_normalized;idx=(1:height(T))';
f=figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 3.25]);
tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
ax=nexttile;semilogy(idx,gap,'o','MarkerSize',4,'Color',teal,'MarkerFaceColor',teal);hold on
semilogy(idx,max(err,1e-17),'x','MarkerSize',4,'Color',orange);yline(1e-10,'--','1e^{-10} target','Color',grey,'FontName','Times New Roman','FontSize',9,'LabelHorizontalAlignment','left');
for b=[12.5 24.5 36.5],xline(b,':','Color',[.8 .8 .8]);end
xlim([0 45]);ylim([4e-18 1e-9]);xticks([1 12 24 36 44]);xlabel('Prespecified case index');ylabel('Normalized gap or error');
title('(a) Independent global brackets','FontWeight','normal');box on
legend({'Final global gap','Feasible-extremum discrepancy'},'Location','northeast','FontSize',8,'Box','on','EdgeColor','white');
ax=nexttile;loglog(T.production_seconds,T.independent_seconds,'o','MarkerSize',5,'MarkerFaceColor',teal,'Color',teal);hold on
lo=min([T.production_seconds;T.independent_seconds])/1.8;hi=max([T.production_seconds;T.independent_seconds])*1.8;
loglog([lo hi],[lo hi],'--','Color',grey);xlim([lo hi]);ylim([lo hi]);axis square
for k=[3 4]
 col=orange;if k==4,col=purple;end
 loglog(T.production_seconds(k),T.independent_seconds(k),'o','MarkerSize',6,'MarkerFaceColor',col,'Color',col);
 label='Mixed-knee edge';if k==4,label='Mixed-knee ridge';end
 text(T.production_seconds(k)*1.2,T.independent_seconds(k),label,'FontSize',8.5,'Color',col);
end
xlabel('Boundary algorithm time (s)');ylabel('Bernstein reference time (s)');title('(b) Sequential elapsed time','FontWeight','normal');box on
exportone(f,out,'Independent_Extrema');
F=table(idx,T.case_id,gap,err,T.production_seconds,T.independent_seconds,'VariableNames', ...
 {'case_index','case_id','final_gap_normalized','feasible_extremum_discrepancy','boundary_seconds','Bernstein_seconds'});
writetable(F,fullfile(out,'Independent_Extrema_data.csv'));
f=figure('Visible','off','Color','w','Units','inches','Position',[1 1 7.2 5.65]);
tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
nexttile;hold on; cols=[orange;purple];labels={'Mixed-knee edge','Mixed-knee ridge'};
for kk=1:2
 k=kk+2;H=s.allR{k}.history;g=max(H(:,4)-H(:,3),H(:,6)-H(:,5));
 loglog(H(:,1)+1,g,'-o','Color',cols(kk,:),'MarkerSize',3);
end
set(gca,'XScale','log','YScale','log');yline(1e-10,'--','Color',grey);xlim([.75 1.1*max(s.allR{4}.history(:,1)+1)]);ylim([1e-12 1]);xlabel('Subdivisions + 1');ylabel('Global gap / S');
title('(a) Bound convergence','FontWeight','normal');legend(labels,'Location','northeast','Box','off','FontSize',9);box on
nexttile;loglog(T.initial_triangles,T.independent_seconds,'o','Color',teal,'MarkerFaceColor',teal,'MarkerSize',4);hold on
loglog(T.initial_triangles(4),T.independent_seconds(4),'o','Color',purple,'MarkerFaceColor',purple,'MarkerSize',6);
xlim([.75 1.1*max(T.initial_triangles)]);
xlabel('Initial triangles');ylabel('Bernstein time (s)');title('(b) Partition size and search cost','FontWeight','normal');box on
nexttile;g=strcmp(T.group,'generated');sel=find(g);hold on
for j=1:3
 ids=sel(j:3:end);loglog(T.segments_A(ids),T.independent_seconds(ids),'-o','MarkerSize',4);
end
set(gca,'XScale','log','YScale','log');xticks([2 4 8 16]);xlim([1.6 20]);ylim([min(T.independent_seconds(sel))/1.3 max(T.independent_seconds(sel))*1.4]);xlabel('PWL segments per response');ylabel('Bernstein time (s)');
title('(c) Fixed generated boxes','FontWeight','normal');legend({'Full clipped square','Separated rectangle','Overlapping rectangle'},'Location','northwest','FontSize',8,'Box','off');box on
nexttile;hold on
for kk=1:2
 k=kk+2;H=s.allR{k}.history;truth=s.C(k).analytic(2)/s.allR{k}.scale;
 semilogx(H(:,1)+1,H(:,6)-truth,'-','Color',cols(kk,:));
 semilogx(H(:,1)+1,truth-H(:,5),'--','Color',cols(kk,:));
end
set(gca,'XScale','log','YScale','log');xlim([.75 1.1*max(s.allR{4}.history(:,1)+1)]);ylim([1e-13 1]);xlabel('Subdivisions + 1');ylabel('Error from analytic maximum / S');
title('(d) Independent analytic check','FontWeight','normal');legend({'Edge: upper bound','Edge: feasible value','Ridge: upper bound','Ridge: feasible value'},'Location','northeast','FontSize',8,'Box','off');box on
exportone(f,out,'Independent_Extrema_Diagnostics');
save(fullfile(out,'figure_arrays.mat'),'T','gap','err','idx','s');
end
function exportone(f,out,name)
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'code'));
apply_panel_only_style(f,name);
set(f,'PaperPositionMode','auto','Renderer','painters');savefig(f,fullfile(out,[name '.fig']));
print(f,fullfile(out,[name '.svg']),'-dsvg','-painters');
exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector');
exportgraphics(f,fullfile(out,[name '.png']),'Resolution',180);close(f);
end
