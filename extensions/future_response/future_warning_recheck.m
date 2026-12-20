function R=future_warning_recheck(runId,sourceRunId)
if nargin<2,sourceRunId='response_updates';end
ext=fileparts(mfilename('fullpath'));root=fileparts(fileparts(ext));addpath(fullfile(root,'code'),fullfile(root,'code','comparison'));
out=fullfile(ext,'results',runId);assert(~isfolder(out));mkdir(out);diary(fullfile(out,'diary.log'));cl=onCleanup(@()diary('off'));started=tic;
source=fullfile(ext,'results',sourceRunId);z=load(fullfile(source,'response_suite.mat'));C=z.C;
T=readtable(fullfile(source,'query_results.csv'),'TextType','string');ar=readtable(fullfile(source,'frozen_archives.csv'),'TextType','string');rows=struct([]);fixtures=struct([]);
for k=1:height(T)
 if T.root_warning_boxes(k)==0,continue;end
 c=find(string({C.id})==T.case_id(k));A=C(c).A;B=C(c).B;B.factor=1+T.threshold_pct(k)/100;
 ai=find(ar.builder==T.builder(k)&ar.cells==T.cells(k));z=load(fullfile(source,ar.file(ai)));G=z.G;z=load(fullfile(source,sprintf('bounds_%03d.mat',k)));ids=find(z.info.rootWarnings);
 [L,U,alt]=sharp_box_bounds_full_degree(A,B,G(ids,:));
 scale=fatigue_phi(response_range(A,G(ids,1),G(ids,4)))*A.factor+fatigue_phi(response_range(B,G(ids,1),G(ids,4)))*B.factor;
 discrepancy=max(abs([L-z.lo(ids),U-z.hi(ids)]),[],2)./max(scale,realmin);
 for j=1:numel(ids)
  ix=ids(j);rec=struct('query_row',k,'case_id',T.case_id(k),'builder',T.builder(k),'cells',T.cells(k),'threshold_pct',T.threshold_pct(k),'cell_index',ix,'near_multiple_count',z.info.nearMultipleRootCount(ix),'original_root_residual',z.info.maxNormalizedRootResidual(ix),'residual_exceeds_tolerance',z.info.maxNormalizedRootResidual(ix)>256*eps,'full_degree_fallback_edges',z.info.fullDegreeFallbackEdges(ix),'original_lower',z.lo(ix),'original_upper',z.hi(ix),'full_degree_lower',L(j),'full_degree_upper',U(j),'local_scale',scale(j),'bounds_discrepancy_normalized',discrepancy(j),'full_degree_root_warnings',alt.rootWarnings(j));rows=future_append(rows,rec);
  fixtures=future_append(fixtures,struct('record',rec,'A',A,'B',B,'G',G(ix,:),'original_argmin',z.info.argmin(ix,:),'original_argmax',z.info.argmax(ix,:),'full_degree_argmin',alt.argmin(j,:),'full_degree_argmax',alt.argmax(j,:)));
 end
end
W=struct2table(rows);writetable(W,fullfile(out,'warning_cell_rechecks.csv'));write_json(fullfile(out,'all_warning_fixtures.json'),fixtures);save(fullfile(out,'all_warning_fixtures.mat'),'fixtures','-v7');
[~,r1]=max(W.original_root_residual);[~,r2]=max(W.bounds_discrepancy_normalized);[~,r3]=max(W.near_multiple_count);[~,first]=unique(W.case_id,'stable');sel=unique([r1;r2;r3;first]);write_json(fullfile(out,'representative_warning_fixtures.json'),fixtures(sel));
R=struct('passed',all(W.bounds_discrepancy_normalized<=1e-10),'warning_cell_occurrences',height(W),'near_multiple_cell_occurrences',nnz(W.near_multiple_count>0),'high_residual_cell_occurrences',nnz(W.residual_exceeds_tolerance),'both_warning_types',nnz(W.near_multiple_count>0 & W.residual_exceeds_tolerance),'max_original_root_residual',max(W.original_root_residual),'max_full_degree_bounds_discrepancy_normalized',max(W.bounds_discrepancy_normalized),'full_degree_warning_cells',nnz(W.full_degree_root_warnings),'representative_fixtures',numel(sel),'source_run',sourceRunId,'elapsed_seconds',toc(started),'qualification','The full-degree equations use the same geometric partition and root isolation as the reduced solver.');write_json(fullfile(out,'summary.json'),R);disp(R);assert(R.passed);
end
