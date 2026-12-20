function run_analysis(stage,runId,varargin)
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')),'Use a simple fresh run identifier.');
root=fileparts(fileparts(mfilename('fullpath')));stage=char(stage);
switch stage
 case 'future_response'
  addpath(fullfile(root,'extensions','future_response'));
  if isempty(varargin),mode='full';else,mode=varargin{1};end
  run_future_response(runId,mode);
 case 'independent_extrema'
  addpath(fullfile(root,'extensions','independent_extrema'));
  if isempty(varargin),mode='campaign';else,mode=varargin{1};end
  run_independent_extrema(runId,mode);
 case 'scale_robustness'
  addpath(fullfile(root,'extensions','scale_robustness'));
  maxNumCompThreads(8);
  run_scale_robustness(runId);
 case 'weight_linked'
  run_weight_linked(runId,varargin{:});
 case 'weight_assignment'
  run_weight_assignment(runId,varargin{:});
 case 'source_groups'
  run_source_groups(runId,varargin{:});
 case 'fixed_placement'
  run_fixed_placement(runId,varargin{:});
 case 'coupling_limits'
  run_coupling_limits(runId,varargin{:});
 case 'margin_screen'
  run_margin_screen(runId,varargin{:});
 case 'order_probability'
  run_order_probability(runId,varargin{:});
 case 'scale_dependence'
  run_scale_dependence(runId);
 case 'comparison_figures'
  addpath(fullfile(root,'extensions','comparison_figures'));
  run_comparison_figures(runId);
 otherwise
  run_all(stage,runId,varargin{:});
end
end
