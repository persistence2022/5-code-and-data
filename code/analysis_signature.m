function S=analysis_signature(root,files)
records=cell(numel(files),1);joined='';
for k=1:numel(files)
 p=files{k};assert(~contains(p,'..') && isempty(regexp(p,'^([A-Za-z]:|[/\\])','once')));
 fid=fopen(fullfile(root,p),'rb');assert(fid>=0,'Missing dependency %s',p);
 bytes=fread(fid,Inf,'*uint8');fclose(fid);h=hashBytes(bytes);
 records{k}=struct('path',p,'sha256',h,'bytes',numel(bytes));
 joined=[joined p ':' h newline];
end
S=struct('sha256',hashBytes(unicode2native(joined,'UTF-8')),'dependencies',[records{:}]);
end
function h=hashBytes(b)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);x=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(x,2)',1,[]));
end
