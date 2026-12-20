function export_delivered_figures(output_directory)
if nargin<1,error('Specify a fresh absolute output directory.');end
target=char(output_directory);
assert(ispc && java.io.File(target).isAbsolute() && ~isfolder(target) && ~isfile(target),'Specify a new absolute path on Windows.')
root=fileparts(fileparts(mfilename('fullpath')));
c=scale_zero_contours;
t=readtable(fullfile(root,'figures','data','FigS09_zero_contours.csv'),'TextType','string');
assert(isequal(c.hotspot,t.hotspot) && height(c)==18)
assert(all(abs(c{:,2:5}-t{:,2:5})<1e-11,'all') && all(abs(c.contrast_over_nominal)<1e-10))
draw_publication_plots(target,[],'all');
writetable(c,fullfile(target,'FigS09_zero_contours.csv'))
for name=["Fig01_workflow","FigS09_response_scale_domains"]
 copy_verified_workflow_figure(fullfile(root,'figures','native',name+".pptx"),fullfile(root,'figures','publication'),target);
end
abstract=fullfile(root,'artwork_sources','graphical_abstract');
copy_verified_workflow_figure(fullfile(abstract,'graphical_abstract.pptx'),abstract,target);
assert(numel(dir(fullfile(target,'*.pdf')))==23 && numel(dir(fullfile(target,'*.fig')))==20)
end
