function R=run_comparison_figures(runId)
ext=fileparts(mfilename('fullpath'));root=fileparts(fileparts(ext));addpath(fullfile(root,'code'),fullfile(root,'extensions','future_response'));
out=fullfile(ext,'results',runId);assert(~isfolder(out)&&~isfile(out),'Use a fresh figure run.');mkdir(out);
paths={'figures/data/Fig05_timing_summary.csv','figures/data/Fig05_K2_pair_accuracy.csv',...
 'extensions/future_response/results/response_updates/point_results.csv','extensions/future_response/results/response_updates/query_results.csv',...
 'extensions/independent_extrema/runs/global_extrema/case_results.csv',...
 'extensions/scale_robustness/results/scale_sensitivity/scale_margins.csv'};
data=cell(6,1);manifest=struct('path',{},'sha256',{});
for i=1:6
 p=fullfile(root,paths{i});assert(isfile(p),'Missing authoritative panel input: %s',p);data{i}=readtable(p,'TextType','string');
 copyfile(p,fullfile(out,sprintf('panel_%s_source.csv',char('a'+i-1))));manifest(end+1)=struct('path',paths{i},'sha256',future_hash(p));
end
T=data{1};K=data{2};P=data{3};Q=data{4};G=data{5};S=data{6};assert(height(K)==30&&height(P)==20&&height(Q)==360&&height(G)==44&&height(S)==30);
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultLegendFontName','Times New Roman',...
 'defaultAxesFontSize',8.5,'defaultAxesLineWidth',.7,'defaultLineLineWidth',1.15,'defaultTextInterpreter','tex','defaultLegendInterpreter','tex');
f=figure('Color','w','Units','inches','Position',[1 1 6.77 7.0],'Visible','off','Renderer','painters');
tl=tiledlayout(f,3,2,'Padding','compact','TileSpacing','compact');navy=[.12 .28 .49];teal=[.03 .52 .50];orange=[.80 .33 .12];gray=[.48 .48 .48];cols=[navy;teal];marks={'o','s'};
ax=nexttile(tl);hold(ax,'on');hh=gobjects(1,2);
for h=1:2
 rows=T(T.hotspot=="TC"+h+"-18",:);[~,ord]=sort(rows.method);rows=rows(ord,:);x=(1:4)+(h-1.5)*.14;
 for j=1:4,plot(ax,[x(j) x(j)],[rows.min_ms(j) rows.max_ms(j)],'-','Color',cols(h,:));end
 hh(h)=plot(ax,x,rows.median_ms,marks{h},'Color',cols(h,:),'MarkerFaceColor',cols(h,:),'LineStyle','none','MarkerSize',3.8);
end
set(ax,'YScale','log');ylim(ax,[.05 2000]);yticks(ax,[.1 1 10 100 1000]);xticks(ax,1:4);xticklabels(ax,{'Interval','Sharp','Direct','K2'});xlim(ax,[.5 4.5]);
ylabel(ax,'Resident time (ms)');title(ax,'(a) Original query cost','FontWeight','normal','FontSize',9.5);legend(ax,hh,{'TC1','TC2'},'Location','northwest','Box','off','FontSize',8);grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');
for h=1:2
 rows=sortrows(K(K.hotspot=="TC"+h+"-18",:),{'beta_A','beta_B'});plot(ax,1:15,rows.k2_error_nominal*1e15,['-' marks{h}],'Color',cols(h,:),'MarkerFaceColor',cols(h,:),'MarkerSize',3.2);
end
xlim(ax,[.5 15.5]);xticks(ax,[1 5 10 15]);xlabel(ax,'Within-hotspot pair index');ylabel(ax,'K2 error / D_B (\times10^{-15})');title(ax,'(b) Admitted-family accuracy','FontWeight','normal','FontSize',9.5);grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');new=P(~P.is_control,:);
for h=1:2
 rows=new(new.hotspot=="TC"+h+"-18",:);plot(ax,(1:8)+(h-1.5)*.17,abs(rows.K2_contrast_error_pp),marks{h},'Color',cols(h,:),'MarkerFaceColor',cols(h,:),'LineStyle','none','MarkerSize',3.8);
end
plot(ax,1:8,max(reshape(abs(new.rebuilt_contrast_error_pp),8,2),[],2),'x','Color',orange,'LineStyle','none','MarkerSize',4);
xlim(ax,[.4 8.6]);ylim(ax,[-.08 2.05]);xticks(ax,1:8);xlabel(ax,'Prescribed update index');ylabel(ax,'Absolute contrast error (pp)');title(ax,'(c) Future point-rule accuracy','FontWeight','normal','FontSize',9.5);
legend(ax,{'K2, TC1','K2, TC2','Rebuilt finite suite'},'Location','northwest','Box','off','FontSize',8);grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');budgets=[128 512 2048];builders=["geometry","decision"];counts=struct([]);
for b=1:2
 vals=zeros(1,3);for j=1:3,m=~Q.is_control&Q.builder==builders(b)&Q.cells==budgets(j);vals(j)=sum(Q.resolved(m));counts=future_append(counts,struct('builder',builders(b),'cells',budgets(j),'payload_KiB',budgets(j)*40/1024,'resolved',vals(j),'tasks',sum(m)));end
 plot(ax,budgets*40/1024,vals,['-' marks{b}],'Color',cols(b,:),'MarkerFaceColor',cols(b,:),'MarkerSize',4);
end
yline(ax,48,'--','Color',gray);text(ax,5.35,49.15,'K2: 48/48 point signs correct','Color',gray,'FontSize',8);
set(ax,'XScale','log');xlim(ax,[4.3 93]);xticks(ax,[5 20 80]);xticklabels(ax,{'5','20','80'});ylim(ax,[31 51]);yticks(ax,[32 36 40 44 48]);xlabel(ax,'Mass/support payload (KiB)');ylabel(ax,'Resolved signs / 48');title(ax,'(d) Frozen-archive decisions','FontWeight','normal','FontSize',9.5);
legend(ax,{'Geometry','Response-informed'},'Location','southeast','Box','off','FontSize',8);grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');gap=max(G.min_gap_normalized,G.max_gap_normalized);tol=1e-10;
plot(ax,1:height(G),gap/tol,'o','Color',navy,'MarkerFaceColor',navy,'LineStyle','none','MarkerSize',3.3);yline(ax,1,'--','Acceptance tolerance','Color',orange,'FontSize',8);
xlim(ax,[0 45]);ylim(ax,[-.04 1.16]);xticks(ax,[1 10 20 30 40 44]);xlabel(ax,'Independent verification case');ylabel(ax,'Global bracket gap / 10^{-10}');title(ax,'(e) Independent global brackets','FontWeight','normal','FontSize',9.5);grid(ax,'on');
ax=nexttile(tl);hold(ax,'on');
for h=1:2
 rows=sortrows(S(S.hotspot=="TC"+h+"-18",:),{'beta_A','beta_B'});plot(ax,1:15,rows.upper_margin_pct,['-' marks{h}],'Color',cols(h,:),'MarkerFaceColor',cols(h,:),'MarkerSize',3.2);
end
set(ax,'YScale','log');ylim(ax,[5e-4 .14]);xlim(ax,[.5 15.5]);xticks(ax,[1 5 10 15]);xlabel(ax,'Within-hotspot pair index');ylabel(ax,'Opposing response-scale margin (%)');title(ax,'(f) Original ranking sensitivity','FontWeight','normal','FontSize',9.5);grid(ax,'on');
set(findall(f,'-property','FontName'),'FontName','Times New Roman'); for aa=findall(f,'Type','axes')', aa.XLabel.FontSize=9; aa.YLabel.FontSize=9; end; drawnow;assert(isempty(findall(f,'Type','image')));apply_panel_only_style(f,'Fig05_computational_scope_and_robustness');savefig(f,fullfile(out,'Fig05_computational_scope_and_robustness.fig'));
exportgraphics(f,fullfile(out,'Fig05_computational_scope_and_robustness.pdf'),'ContentType','vector');print(f,fullfile(out,'Fig05_computational_scope_and_robustness.svg'),'-dsvg','-painters');exportgraphics(f,fullfile(out,'Fig05_computational_scope_and_robustness.png'),'Resolution',220);close(f);
writetable(struct2table(counts),fullfile(out,'panel_d_decision_counts.csv'));writetable(table((1:height(G))',gap,gap/tol,'VariableNames',{'case_index','gap_normalized','gap_over_tolerance'}),fullfile(out,'panel_e_global_gap.csv'));
R=struct('passed',true,'runtime',version,'width_inches',6.77,'height_inches',7.0,'font','Times New Roman','vector',true,'inputs',manifest,'script_sha256',future_hash([mfilename('fullpath') '.m']),'created_at',char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyy-MM-dd''T''HH:mm:ssXXX')));
write_json(fullfile(out,'figure_receipt.json'),R);
end
