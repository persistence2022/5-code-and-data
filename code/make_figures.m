function make_figures(mode,referenceId)
if nargin<1,mode='all';end
assert(strcmp(mode,'all'))
if nargin<2,referenceId='preload_analysis';end
assert(strcmp(referenceId,'preload_analysis'),'The drawing entry reads the supplied publication data.')
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'figures','exports',['export_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
export_delivered_figures(out);
fprintf('Quantitative figures drawn and PowerPoint sources copied to %s.\n',out);
end
