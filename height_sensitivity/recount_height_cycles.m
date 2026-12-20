function recount_height_cycles(outputDirectory,caseIndices)
here=fileparts(mfilename('fullpath'));root=fileparts(here);
if nargin<2,caseIndices=1:342;end
assert(~isfolder(outputDirectory)&&~isfile(outputDirectory),'Choose a fresh output directory.');
T=readtable(fullfile(root,'data','derived_provenance','case_weight_alignment.csv'),'TextType','string','Encoding','UTF-8');
assert(height(T)==342 && numel(unique(T.data_hash))==342);
assert(all(ismember(caseIndices,1:342))&&numel(unique(caseIndices))==numel(caseIndices));
assert(issorted(caseIndices),'Case indices must preserve original order.');
ref115=readArray(fullfile(here,'inputs','cycles115.bin'));
ref117=readArray(fullfile(here,'inputs','cycles117.bin'));
mkdir(outputDirectory);diary(fullfile(outputDirectory,'recount.log'));cl=onCleanup(@()diary('off'));
protocol=struct('knownResults','Stored cycle counts and height effects are known; this is reproduction verification, not preregistration.',...
 'endpointToleranceRelative',1e-12,'countAndCaseIdTolerance',0,'timeIncrementToleranceSeconds',1e-8,...
 'scope','Only MY channels at 11.5 and 23 m; interpolate before counting 11.7 m; two native rainflow calls per selected source case.',...
 'started',char(datetime('now','TimeZone','UTC')),'caseIndices',caseIndices);
writeJson(fullfile(outputDirectory,'protocol.json'),protocol);
raw115=cell(numel(caseIndices),1);raw117=raw115;checks=cell(numel(caseIndices),1);start=tic;
for q=1:numel(caseIndices)
    i=caseIndices(q);rel=replace(T.path(i),"\",filesep);
    p=fullfile(root,'data','source_originals',rel);
    assert(strcmp(numericTextHash(p),T.data_hash(i)),'Source numeric identity mismatch.');
    X=readmatrix(p,'NumHeaderLines',4,'FileType','text');
    assert(size(X,2)==55&&size(X,1)==T.n_rows(i)&&all(isfinite(X),'all'));
    assert(max(abs(diff(X(:,1))-.05))<1e-8);
    Y115=X(:,9)*1e-3;Y23=X(:,15)*1e-3;
    near=Y115+(11.7-11.5)/(23-11.5)*(Y23-Y115);
    f=rainflow(Y115);g=rainflow(near);
    a=[f(:,3)-f(:,2)/2 f(:,3)+f(:,2)/2 f(:,1) repmat(i,size(f,1),1)];
    b=[g(:,3)-g(:,2)/2 g(:,3)+g(:,2)/2 g(:,1) repmat(i,size(g,1),1)];
    A=ref115(ref115(:,4)==i,:);B=ref117(ref117(:,4)==i,:);
    assert(isequal(size(a),size(A))&&isequal(size(b),size(B)),'Cycle row count changed.');
    err115=max(abs(a(:,1:2)-A(:,1:2)),[],'all');err117=max(abs(b(:,1:2)-B(:,1:2)),[],'all');
    tol115=1e-12*max(1,max(abs(A(:,1:2)),[],'all'));tol117=1e-12*max(1,max(abs(B(:,1:2)),[],'all'));
    countIdentity=isequal(a(:,3:4),A(:,3:4))&&isequal(b(:,3:4),B(:,3:4));
    passed=err115<=tol115&&err117<=tol117&&countIdentity;assert(passed,'Rainflow reconstruction failed.');
    checks{q}=struct('case_index',i,'source_rows',size(X,1),'rows115',size(a,1),'rows117',size(b,1),...
       'max_error115',err115,'max_error117',err117,'tolerance115',tol115,'tolerance117',tol117,...
       'multiplicity_and_case_exact',countIdentity,'numeric_source_hash_matches',true,'passed',passed);
    raw115{q}=a;raw117{q}=b;
    if mod(q,30)==0||q==numel(caseIndices),fprintf('Recounted %d/%d cases, %.2f s\n',q,numel(caseIndices),toc(start));end
end
raw115=vertcat(raw115{:});raw117=vertcat(raw117{:});checks=vertcat(checks{:});
writeArray(fullfile(outputDirectory,'cycles115.bin'),raw115);writeArray(fullfile(outputDirectory,'cycles117.bin'),raw117);
writetable(struct2table(checks),fullfile(outputDirectory,'case_recount_checks.csv'));
summary=struct('completed',char(datetime('now','TimeZone','UTC')),'matlabVersion',version,'release',version('-release'),...
 'platform',computer,'rainflowFunction',which('rainflow'),'cases',numel(caseIndices),'rows115',size(raw115,1),'rows117',size(raw117,1),...
 'max_endpoint_error115',max([checks.max_error115]),'max_endpoint_error117',max([checks.max_error117]),...
 'all_multiplicities_and_ids_exact',all([checks.multiplicity_and_case_exact]),'all_passed',all([checks.passed]),...
 'seconds',toc(start),'scope','New native MATLAB rainflow reconstruction from unchanged archived simulated histories; not new simulation or experiment.');
writeJson(fullfile(outputDirectory,'summary.json'),summary);disp(summary);
end
function a=readArray(p)
fid=fopen(p,'r','ieee-le');assert(fid>0);cl=onCleanup(@()fclose(fid));a=fread(fid,[4 Inf],'double')';
end
function writeArray(p,a)
fid=fopen(p,'w','ieee-le');assert(fid>0);cl=onCleanup(@()fclose(fid));n=fwrite(fid,a','double');assert(n==numel(a));
end
function writeJson(p,a)
fid=fopen(p,'w','n','UTF-8');assert(fid>0);cl=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(a,PrettyPrint=true),'char');
end
function h=numericTextHash(p)
t=fileread(p);t=strrep(t,sprintf('\r\n'),sprintf('\n'));t=strrep(t,sprintf('\r'),sprintf('\n'));
lines=split(string(t),newline);if endsWith(t,newline),lines(end)=[];end
bytes=unicode2native(char(join(lines(5:end),newline)),'UTF-8');md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
