function D=load_study_inputs(root)
base=fullfile(root,'data');
D.cy=readArray(base,'original_cycles');D.originalG=readArray(base,'original_geometry');
meta=jsondecode(fileread(fullfile(base,'source_metadata.json')));curves=cell(numel(meta.pre),1);
for k=1:numel(meta.pre)
 c=meta.curves(meta.pre(k));z=struct('x',c.x(:),'y',c.y(:)*sign(c.y(end)-c.y(1))*c.stressFactor,'hotspot',string(c.hotspot),'beta',c.preload,'name',string(c.name),'factor',1);
 assert(all(diff(z.x)>0) && all(diff(z.y)>=0));curves{k}=z;
end
D.curves=[curves{:}];
k=load(fullfile(base,'known_coefficients_rule.mat'),'q');D.k2=k.q;
assert(size(D.cy,1)==181009 && size(D.originalG,1)==14981 && all(D.k2(:,3)>0));
D.mass=sum(D.cy(:,3));
end
function a=readArray(base,name)
s=jsondecode(fileread(fullfile(base,[name '_shape.json'])));
fid=fopen(fullfile(base,[name '.bin']),'r','ieee-le');assert(fid>=0);cl=onCleanup(@()fclose(fid));a=fread(fid,[s(2),s(1)],'double')';
end
