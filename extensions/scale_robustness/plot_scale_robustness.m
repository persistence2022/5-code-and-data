function plot_scale_robustness(runId,figureId)
if nargin<1,runId='scale_sensitivity';end
if nargin<2,figureId='figures002';end
here=fileparts(mfilename('fullpath'));out=fullfile(here,'results',runId,figureId);
assert(~isfolder(out),'Fresh figure directory required');mkdir(out);
T=readtable(fullfile(here,'results',runId,'scale_margins.csv'));
G=readtable(fullfile(here,'results',runId,'scale_grid.csv'));
f=figure('Visible','off','Units','inches','Position',[1 1 6.77 6.2],'Color','w');
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',10);
navy=[.12 .25 .40];teal=[.0 .48 .45];orange=[.82 .39 .16];
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
ax=nexttile;hold on;
for k=1:2
 sel=strcmp(T.hotspot,sprintf('TC%d-18',k));
 semilogy(ax,find(sel),T.upper_margin_pct(sel),'o','Color',navy*(k==1)+teal*(k==2),'MarkerFaceColor',navy*(k==1)+teal*(k==2),'MarkerSize',4.5);
end
set(ax,'YScale','log');ylim([5e-4 .14]);xlim([.5 30.5]);xlabel('Pair index');ylabel('Critical scale amplitude (%)');title('(a) All 30 distinct preload pairs','FontWeight','normal');grid on;box off;
legend('TC1-18','TC2-18','Location','southoutside','Orientation','horizontal','Box','off');
ax=nexttile;eps=unique(G.epsilon_pct);counts=arrayfun(@(e)sum(G.resolved(G.epsilon_pct==e)),eps);
stairs(ax,[0;sort(T.upper_margin_pct);.11],[30;(29:-1:0)';0],'-','Color',navy,'LineWidth',1.25);hold(ax,'on');plot(ax,eps,counts,'o','Color',navy,'MarkerFaceColor',navy,'MarkerSize',4);xlim([-.005 .11]);ylim([-.8 30.8]);
xlabel('Prescribed scale amplitude (%)');ylabel('Signs excluding zero / 30');title('(b) Sign tolerance at fixed loading','FontWeight','normal');grid on;box off;
for k=1:2
 ax=nexttile;hold on;pid=[11 26];g=G(G.pair_id==pid(k) & G.epsilon_pct<=.101,:);
 plot(g.epsilon_pct,100*g.lower_over_nominal_DB,'-o','Color',teal,'MarkerSize',4,'LineWidth',1.2);
 plot(g.epsilon_pct,100*g.upper_over_nominal_DB,'-s','Color',orange,'MarkerSize',4,'LineWidth',1.2);
 yline(0,':','Color',navy);xline(T.upper_margin_pct(pid(k)),':','Color',[.4 .4 .4]);
 xlabel('Prescribed scale amplitude (%)');ylabel('Contrast / nominal D_B (%)');xlim([-.005 .105]);if k==1,ylim([-.10 1.55]);else,ylim([-1.55 .08]);end;grid on;box off;
 title(sprintf('(%s) TC%d-18, preload 0.5 versus 1',char('b'+k),k),'FontWeight','normal');
 if k==1,legend('Lower endpoint','Upper endpoint','Location','southoutside','Orientation','horizontal','Box','off');end
end
root=fileparts(fileparts(here));addpath(fullfile(root,'code'));
apply_panel_only_style(f,'Scale_Robustness');
exportgraphics(f,fullfile(out,'Scale_Robustness.pdf'),'ContentType','vector');
print(f,fullfile(out,'Scale_Robustness.svg'),'-dsvg','-painters');
exportgraphics(f,fullfile(out,'Scale_Robustness.png'),'Resolution',220);savefig(f,fullfile(out,'Scale_Robustness.fig'));close(f);
writetable(T,fullfile(out,'panel_a_margins.csv'));writetable(table(eps,counts),fullfile(out,'panel_b_counts.csv'));writetable(G(ismember(G.pair_id,[11 26]),:),fullfile(out,'panel_cd_envelopes.csv'));
end
