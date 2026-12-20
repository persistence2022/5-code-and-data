function summary=run_independent_extrema(runId,mode)
if nargin<2,mode='campaign';end
assert(any(strcmp(mode,{'modules','smoke','campaign','supplement','warnings'})));
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')),'Invalid runId.');
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));addpath(fullfile(root,'code'));
out=fullfile(here,'runs',runId);assert(~isfolder(out),'Run directory already exists; use a new runId.');mkdir(out);
diary(fullfile(out,'diary.log'));cleanup=onCleanup(@()diary('off'));
maxNumCompThreads(1);
opt=struct('tolerance',1e-10,'maxSplits',40000,'maxSeconds',20,'roundoffAllowance',2048*eps);
extraFiles={};
if strcmp(mode,'supplement')
 [C,selection,extraFiles]=independent_archive_cases(root);writetable(selection,fullfile(out,'archive_selection.csv'));
elseif strcmp(mode,'warnings')
 path=fullfile(root,'extensions','future_response','results','root_diagnostics','representative_warning_fixtures.json');
 J=jsondecode(fileread(path));base=independent_cases(root);C=base([]);extraFiles={path};
 for k=1:numel(J)
  A=struct('x',J(k).A.x(:),'y',J(k).A.y(:),'factor',J(k).A.factor);B=struct('x',J(k).B.x(:),'y',J(k).B.y(:),'factor',J(k).B.factor);
  C(k)=struct('id',sprintf('warning_%02d_%s_q%03d_cell%04d',k,J(k).record.case_id,J(k).record.query_row,J(k).record.cell_index), ...
   'group','posthoc_warning','A',A,'B',B,'G',J(k).G(:)','analytic',[nan nan]);
 end
 copyfile(path,fullfile(out,'source_warning_records.json'));
else,C=independent_cases(root);end
save(fullfile(out,'cases.mat'),'C');writejson(fullfile(out,'cases.json'),C);writejson(fullfile(out,'options.json'),opt);
env=struct('version',version,'release',version('-release'),'computer',computer,'threads',maxNumCompThreads,'startedUTC',utc(), ...
 'cwd',pwd,'temp',tempdir,'prefdir',prefdir,'toolboxes',ver,'fmincon',which('fmincon'),'GlobalSearch',which('GlobalSearch'),'intval',which('intval'), ...
 'processor',getenv('PROCESSOR_IDENTIFIER'),'os',getenv('OS'), ...
 'production',which('sharp_box_bounds'),'independent',which('bernstein_global_bounds'),'timingMode',mode);
writejson(fullfile(out,'environment.json'),env);
files=[dir(fullfile(here,'*.m'));dir(fullfile(here,'*.md'))];paths=arrayfun(@(x)fullfile(x.folder,x.name),files,'UniformOutput',false);
mkdir(fullfile(out,'executed_source'));for k=1:numel(files),copyfile(paths{k},fullfile(out,'executed_source',files(k).name));end
copyfile(fullfile(root,'code','sharp_box_bounds.m'),fullfile(out,'executed_source','production_sharp_box_bounds_snapshot.m'));
paths=[paths;{fullfile(root,'code','sharp_box_bounds.m');fullfile(root,'data','source_metadata.json');fullfile(root,'data','original_geometry.bin'); ...
 fullfile(root,'data','original_geometry_shape.json');fullfile(root,'verification','mathematical_benchmarks','test_cases.json');fullfile(out,'cases.mat');fullfile(out,'cases.json');fullfile(out,'options.json')}];
paths=[paths;extraFiles(:)];
hashes=cell(size(paths));for k=1:numel(paths),hashes{k}=sha(paths{k});end
writetable(table(string(paths),string(hashes),'VariableNames',{'path','sha256'}),fullfile(out,'manifest_sha256.csv'));
M=test_independent_modules(C,opt);writetable(M,fullfile(out,'module_tests.csv'));disp(M);assert(all(M.passed),'Structural module test failed.');
if strcmp(mode,'modules'),summary=struct('status','passed','tests',height(M));writejson(fullfile(out,'summary.json'),summary);return,end
warmAll=independent_cases(root);warm=warmAll(2);bernstein_global_bounds(warm.A,warm.B,warm.G,opt);sharp_box_bounds(warm.A,warm.B,warm.G);
if strcmp(mode,'smoke'),ids=1:4;else,ids=1:numel(C);end
rows=struct([]);allR=cell(numel(ids),1);
for ii=1:numel(ids)
 k=ids(ii);x=C(k);fprintf('CASE %d/%d %s\n',ii,numel(ids),x.id);
 R=bernstein_global_bounds(x.A,x.B,x.G,opt);allR{ii}=R;
 t=tic;[L,U,info]=sharp_box_bounds(x.A,x.B,x.G);tp=toc(t);
 S=R.scale;contain=max([0,(R.min_lower-L)/S,(L-R.min_upper)/S,(R.max_lower-U)/S,(U-R.max_upper)/S]);
 witness=independent_value(x.A,x.B,[R.argmin;R.argmax]);werr=max(abs(witness-[R.min_upper;R.max_lower]))/S;
 feas=all([R.argmin;R.argmax]>=[x.G(1) x.G(3)]-2e-14*max(1,max(abs(x.G(1:4)))),'all')&&all([R.argmin;R.argmax]<=[x.G(2) x.G(4)]+2e-14*max(1,max(abs(x.G(1:4)))),'all')&&R.argmin(1)<=R.argmin(2)&&R.argmax(1)<=R.argmax(2);
 ae=nan;if all(isfinite(x.analytic)),ae=max(abs([R.min_upper R.max_lower]-x.analytic))/S;end
 row=struct('case_id',string(x.id),'group',string(x.group),'segments_A',numel(x.A.x)-1,'segments_B',numel(x.B.x)-1, ...
  'status',string(R.status),'scale',S,'production_min',L,'production_max',U,'reference_min_lower',R.min_lower,'reference_min_upper',R.min_upper, ...
  'reference_max_lower',R.max_lower,'reference_max_upper',R.max_upper,'min_gap_normalized',R.min_gap,'max_gap_normalized',R.max_gap, ...
  'incumbent_error_normalized',max(abs([R.min_upper-L R.max_lower-U]))/S,'bracket_violation_normalized',contain, ...
  'analytic_incumbent_error_normalized',ae,'witness_reconstruction_error_normalized',werr,'witness_feasible',feas, ...
  'initial_triangles',R.mesh.initial_triangles,'knee_crossings',R.mesh.knee_crossings,'subdivisions',R.splits, ...
  'independent_seconds',R.seconds,'production_seconds',tp,'production_root_warning',info.rootWarningBoxCount);
 if ii==1,rows=row;else,rows(ii)=row;end
 H=array2table(R.history,'VariableNames',{'subdivisions','seconds','min_lower_normalized','min_upper_normalized','max_lower_normalized','max_upper_normalized','active_nodes'});
 writetable(H,fullfile(out,[x.id '_history.csv']));writetable(struct2table(rows),fullfile(out,'case_results.csv'));
 save(fullfile(out,'results.mat'),'C','ids','allR','rows','opt');
 fprintf('%s gap %.3g splits %d independent %.4gs production %.4gs\n',R.status,max(R.min_gap,R.max_gap),R.splits,R.seconds,tp);
end
T=struct2table(rows);summary=struct('mode',mode,'caseCount',height(T),'converged',nnz(T.status=="converged"),'notConverged',nnz(T.status~="converged"), ...
 'maxBracketViolationNormalized',max(T.bracket_violation_normalized),'allBracketsContainProductionWithinAllowance',all(T.bracket_violation_normalized<=opt.roundoffAllowance), ...
 'maxWitnessReconstructionErrorNormalized',max(T.witness_reconstruction_error_normalized),'allWitnessesFeasible',all(T.witness_feasible), ...
 'maxAnalyticIncumbentErrorNormalized',max(T.analytic_incumbent_error_normalized,[],'omitnan'), ...
 'maxProductionIncumbentErrorNormalized',max(T.incumbent_error_normalized), ...
 'allConvergedMatchTarget',all(max(T.min_gap_normalized(T.status=="converged"),T.max_gap_normalized(T.status=="converged"))<=opt.tolerance), ...
 'independentTotalSeconds',sum(T.independent_seconds),'productionTotalSeconds',sum(T.production_seconds),'finishedUTC',utc(), ...
 'machineCertified',false,'qualification','Custom implementation of established Bernstein full-domain branch-and-bound. Double precision with a fixed numerical allowance; no proved floating-point enclosure.');
writejson(fullfile(out,'summary.json'),summary);disp(summary);
end
function s=utc(),s=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSSXXX'));end
function writejson(path,x)
f=fopen(path,'w','n','UTF-8');assert(f>=0);c=onCleanup(@()fclose(f));fprintf(f,'%s\n',jsonencode(x,PrettyPrint=true));
end
function h=sha(path)
f=fopen(path,'r');assert(f>=0);c=onCleanup(@()fclose(f));bytes=fread(f,inf,'*uint8');md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
