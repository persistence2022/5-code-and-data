function run_all(stage,runId,referenceId)
if nargin<1,stage='smoke';end
if nargin<2,runId=[stage '_' char(datetime('now','Format','yyyyMMdd_HHmmss'))];end
if nargin<3,referenceId='preload_analysis';end
addpath(fileparts(mfilename('fullpath')));
switch stage
 case {'modules','smoke','formal'},run_study(stage,runId);
 case 'external',run_external_benchmark(runId);
 case 'joint',run_joint_benchmark(runId,referenceId);
 case 'interpretation',run_interpretation(referenceId,runId);
 case 'threshold',run_threshold_analysis(referenceId,runId);
 case 'mechanism',run_response_mechanism(runId);
 case 'figures',make_figures('all',referenceId);
 otherwise,error('Unknown stage. Use modules, smoke, formal, external, joint, interpretation, threshold, mechanism or figures.');
end
end
