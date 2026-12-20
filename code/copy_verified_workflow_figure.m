function record = copy_verified_workflow_figure(native_file,publication_directory,output_directory)
[~,stem,ext]=fileparts(char(native_file));
assert(strcmpi(ext,'.pptx') && ismember(string(stem),["Fig01_workflow","FigS09_response_scale_domains","graphical_abstract"]))
m=jsondecode(fileread(fullfile(publication_directory,[stem '.json'])));
assert(strcmp(m.figure_id,stem) && strcmp(m.source_kind,'PowerPoint'))
names={m.native_file,m.pdf_file,m.emf_file,m.svg_file};
extensions={'.pptx','.pdf','.emf','.svg'};
hashes={m.native_sha256,m.pdf_sha256,m.emf_sha256,m.svg_sha256};
sources={native_file,fullfile(publication_directory,names{2}),fullfile(publication_directory,names{3}),fullfile(publication_directory,names{4})};
for k=1:4
 assert(strcmp(names{k},[stem extensions{k}]) && isfile(sources{k}) && strcmpi(file_sha256(sources{k}),hashes{k}), ...
  'PublicationFigure:Digest','Inconsistent PowerPoint source or vector export for %s.',stem)
 assert(~isfile(fullfile(output_directory,names{k})),'Supply a new output location.')
end
if ~isfolder(output_directory),mkdir(output_directory);end
for k=1:4
 target=fullfile(output_directory,names{k});
 copyfile(sources{k},target);
 assert(strcmpi(file_sha256(target),hashes{k}),'PublicationFigure:CopyMismatch','Copied artwork checksum differs.')
end
record=struct('native_sha256',m.native_sha256,'pdf_sha256',m.pdf_sha256,'emf_sha256',m.emf_sha256,...
 'svg_sha256',m.svg_sha256,'source_kind','PowerPoint','source_editable',true,'validated_exports_copied',true,'artwork_rerendered',false);
end

function hash=file_sha256(path)
fid=fopen(path,'rb');
if fid<0,error('PublicationFigure:UnreadableFile','Cannot read %s',path);end
cleanup=onCleanup(@()fclose(fid));            
bytes=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);
digest=typecast(md.digest(),'uint8');
hash=lower(reshape(dec2hex(digest,2).',1,[]));
end
