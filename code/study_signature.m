function S=study_signature(root,extraFiles)
if nargin<2,extraFiles={};end
validate_study_config(jsondecode(fileread(fullfile(root,'config','study.json'))));
files={'config/study.json','config/protocol.json','data/original_cycles.bin','data/original_cycles_shape.json','data/original_geometry.bin','data/original_geometry_shape.json','data/source_metadata.json','data/known_coefficients_rule.mat'};
names={'run_study','interval_bounds','build_archive','damage_values','response_range','fatigue_phi','load_study_inputs','sharp_box_bounds','test_weighted_kernel','study_signature','write_json','validate_study_config','run_all'};
for k=1:numel(names),files{end+1}=['code/' names{k} '.m'];end
files=[files,{'scripts/launch_matlab.py'},extraFiles];
records=cell(numel(files),1);full='';
for k=1:numel(files)
 fid=fopen(fullfile(root,files{k}),'rb');assert(fid>=0);b=fread(fid,Inf,'*uint8');fclose(fid);h=hashBytes(b);
 records{k}=struct('path',files{k},'sha256',h,'bytes',numel(b));full=[full files{k} ':' h newline];
end
S=struct('sha256',hashBytes(unicode2native(full,'UTF-8')),'dependencies',[records{:}]);
end
function h=hashBytes(b)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);x=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(x,2)',1,[]));
end
