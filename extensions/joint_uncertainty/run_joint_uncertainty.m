function run_joint_uncertainty(out)
ext=fileparts(mfilename('fullpath'));root=fileparts(fileparts(ext));
if nargin<1,out=fullfile(root,'results','joint_uncertainty_reproduction');end
addpath(ext);
run_joint_information_scale(root,out);
validate_joint_bounds(root,out);
plot_joint_information_scale(fullfile(out,'joint_information_scale.csv'),out);
end
