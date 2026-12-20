function run_joint_benchmark(runId,referenceId)
if nargin<2,referenceId='preload_analysis';end
assert(~isempty(regexp(referenceId,'^[A-Za-z0-9_-]+$','once')));
if nargin<1,runId='ideal_joint_reproduction';end
assert(~isempty(regexp(runId,'^[A-Za-z0-9_-]+$','once')));
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'code'));
out=fullfile(root,'results',runId);assert(~isfolder(out));mkdir(out);
diary(fullfile(out,'diary.log'));cl=onCleanup(@()diary('off'));
cfg=jsondecode(fileread(fullfile(root,'config','joint_protocol.json')));
started=char(datetime('now','TimeZone','local','Format','yyyy-MM-dd''T''HH:mm:ssXXX'));
signature=study_signature(root);reference=jsondecode(fileread(fullfile(root,'results',referenceId,'signature.json')));
assert(strcmp(signature.sha256,reference.sha256),'Core changed since referenced formal run.');
jointSignature=study_signature(root,{'config/joint_protocol.json','code/run_joint_benchmark.m'});
write_json(fullfile(out,'signature.json'),jointSignature);
C=cfg.stiffness_fraction_C;area=cfg.bolt_area_mm2;preloads=cfg.preloads_kN(:)';
curves={};curveRows={};tests={};
for k=1:numel(preloads)
    p0=preloads(k);sep=p0/(1-C);x=[0;sep;cfg.load_domain_kN(2)];y=max(p0+C*x,x)*1000/area;
    curves{k}=struct('x',x,'y',y,'factor',1,'hotspot',"ideal_joint",'beta',p0/100,'name',sprintf('P0_%g_kN',p0));
    err=abs(p0+C*sep-sep)/max(1,sep);
    tests{k}=struct('preload_kN',p0,'separation_kN',sep,'continuity_relative_residual',err,'continuity_passed',err<=1e-12);
    for j=1:numel(x)
        curveRows{end+1}=struct('preload_kN',p0,'separation_kN',sep,'load_kN',x(j),'bolt_force_kN',y(j)*area/1000,'stress_MPa',y(j));
    end
end
curves=[curves{:}];tests=struct2table([tests{:}]);
cy=makeMeasure(cfg.load_domain_kN,cfg.load_nodes);assert(size(cy,1)==8256);
rangeChecks={};allKernel=zeros(size(cy,1),numel(curves));
for k=1:numel(curves)
    s=preloads(k)/(1-C);r=response_range(curves(k),cy(:,1),cy(:,2));
    analytic=(C*(cy(:,2)-cy(:,1))+(1-C)*(max(0,cy(:,2)-s)-max(0,cy(:,1)-s)))*1000/area;
    e=max(abs(r-analytic))/max(analytic);
    [d,f]=damage_values(curves(k),cy);allKernel(:,k)=f;
    rangeChecks{k}=struct('preload_kN',preloads(k),'direct_damage',d,'max_range_MPa',max(r), ...
        'max_analytic_range_relative_error',e,'analytic_range_passed',e<=1e-12, ...
        'unseparated_cycle_count',nnz(cy(:,2)<=s),'separated_cycle_count',nnz(cy(:,1)>=s), ...
        'crossing_cycle_count',nnz(cy(:,1)<s & cy(:,2)>s));
end
orderResidual=max(max(allKernel(:,2:end)-allKernel(:,1:end-1),[],2))/max(allKernel,[],'all');
assert(all(tests.continuity_passed) && orderResidual<=1e-12 && all(cellfun(@(x)x.analytic_range_passed,rangeChecks)));
save(fullfile(out,'analytic_inputs.mat'),'cfg','curves','cy','-v7');
writetable(tests,fullfile(out,'mechanical_continuity.csv'));
writetable(struct2table([curveRows{:}]),fullfile(out,'response_curves.csv'));
writetable(struct2table([rangeChecks{:}]),fullfile(out,'analytic_range_checks.csv'));
rows={};archiveRows={};n=0;an=0;
for budget=cfg.archives.budgets(:)'
    [G,details]=build_archive(cy,budget,'geometry',struct([]));an=an+1;
    name=sprintf('archive_geometry_%d.mat',budget);save(fullfile(out,name),'G','details','-v7');
    dd=dir(fullfile(out,name));details.serialized_bytes=dd.bytes;archiveRows{an}=details;
    for p=1:size(cfg.primary_pairs_kN,1)
        pa=cfg.primary_pairs_kN(p,1);pb=cfg.primary_pairs_kN(p,2);
        A=curves(preloads==pa);B=curves(preloads==pb);n=n+1;
        [rec,lo,hi,info,Q]=oneQuery(A,B,G,cy,budget,pa,pb,'full_0_200_kN');
        rows{n}=rec;save(fullfile(out,sprintf('case_%d_%d_%d.mat',budget,pa,pb)),'rec','G','lo','hi','info','Q','-v7');
    end
end
lowCy=makeMeasure(cfg.zero_change_control_domain_kN,cfg.load_nodes);
[lowG,lowDetails]=build_archive(lowCy,cfg.zero_change_control_budget,'geometry',struct([]));
controls={};
for p=1:size(cfg.primary_pairs_kN,1)
    pa=cfg.primary_pairs_kN(p,1);pb=cfg.primary_pairs_kN(p,2);A=curves(preloads==pa);B=curves(preloads==pb);
    [rec,lo,hi,info,Q]=oneQuery(A,B,lowG,lowCy,cfg.zero_change_control_budget,pa,pb,'control_0_50_kN');
    rec.direct_zero_exact=rec.difference==0;rec.raw_sharp_zero_exact=all(lo==0 & hi==0);controls{p}=rec;
    save(fullfile(out,sprintf('control_%d_%d.mat',pa,pb)),'rec','lowG','lo','hi','info','Q','-v7');
end
T=struct2table([rows{:}]);Z=struct2table([controls{:}]);
writetable(T,fullfile(out,'query_results.csv'));writetable(Z,fullfile(out,'zero_change_controls.csv'));
writetable(struct2table([archiveRows{:}]),fullfile(out,'archive_builds.csv'));
result=struct('started',started,'finished',char(datetime('now','TimeZone','local','Format','yyyy-MM-dd''T''HH:mm:ssXXX')), ...
    'core_signature',signature.sha256,'matlab',version,'cycle_rows',size(cy,1),'mass',sum(cy(:,3)), ...
    'source','Axial two-spring joint with free-face loading and reversible separation under prescribed endpoint weights.', ...
    'primary_queries',height(T),'zero_controls',height(Z),'all_numerical_checks_passed',all(T.valid_all) && all(Z.valid_all), ...
    'all_primary_damage_ordered',all(T.difference>=0),'kernel_order_normalized_residual',orderResidual, ...
    'zero_direct_exact',all(Z.direct_zero_exact),'zero_raw_sharp_exact',all(Z.raw_sharp_zero_exact), ...
    'all_primary_sharp_signs_resolved',all(T.sharp_resolved),'machine_certified',false, ...
    'independent_physical_experiment',false, ...
    'protocol_sha256',sha(fullfile(root,'config','joint_protocol.json')),'entry_sha256',sha(mfilename('fullpath')));
write_json(fullfile(out,'summary.json'),result);disp(T);disp(Z);disp(result);
assert(result.all_numerical_checks_passed && result.all_primary_damage_ordered && result.zero_direct_exact && result.zero_raw_sharp_exact);
end
function cy=makeMeasure(domain,n)
x=linspace(domain(1),domain(2),n);[u,v]=ndgrid(x,x);m=u<v;cy=[u(m),v(m),ones(nnz(m),1)/nnz(m)];
end
function [rec,lo,hi,info,Q]=oneQuery(A,B,G,cy,budget,pa,pb,domain)
ta=tic;Q=interval_bounds(A,B,G);ti=toc(ta);ta=tic;[lo,hi,info]=sharp_box_bounds(A,B,G);ts=toc(ta);
ta=tic;da=damage_values(A,cy);db=damage_values(B,cy);td=toc(ta);dh=da-db;
L=[Q.lower,sum(G(:,5).*lo)-Q.padding];U=[Q.upper,sum(G(:,5).*hi)+Q.padding];
violation=max([L-dh,dh-U,0])/(da+db);wv=0;count=0;
for i=0:4
    for j=0:4
        u=grid(G(:,1),G(:,2),i);v=grid(G(:,3),G(:,4),j);m=u<=v;
        a=fatigue_phi(response_range(A,u(m),v(m)));b=fatigue_phi(response_range(B,u(m),v(m)));h=a-b;
        e=max([lo(m)-h,h-hi(m),zeros(size(h))],[],2)./max(a+b,realmin);wv=max(wv,max(e));count=count+numel(e);
    end
end
rec=struct('domain',string(domain),'boxes',size(G,1),'requested_boxes',budget,'preload_A_kN',pa,'preload_B_kN',pb, ...
    'direct_A',da,'direct_B',db,'difference',dh,'change_pct',100*dh/db, ...
    'separate_lower',L(1),'separate_upper',U(1),'standard_lower',L(2),'standard_upper',U(2), ...
    'shared_lower',L(3),'shared_upper',U(3),'sharp_lower',L(4),'sharp_upper',U(4), ...
    'separate_width',(U(1)-L(1))/db,'standard_width',(U(2)-L(2))/db, ...
    'shared_width',(U(3)-L(3))/db,'sharp_width',(U(4)-L(4))/db, ...
    'separate_resolved',L(1)>0||U(1)<0,'standard_resolved',L(2)>0||U(2)<0, ...
    'shared_resolved',L(3)>0||U(3)<0,'sharp_resolved',L(4)>0||U(4)<0, ...
    'aggregate_violation',violation,'local_witness_violation',wv,'witness_points',count, ...
    'valid_all',violation<=1e-10 && wv<=1e-10,'root_warning_boxes',sum(info.rootWarnings), ...
    'interval_seconds_descriptive',ti,'sharp_seconds_descriptive',ts,'direct_seconds_descriptive',td);
end
function x=grid(lo,hi,i)
if i==0,x=lo;elseif i==4,x=hi;else,x=lo+(hi-lo)*i/4;end;x=min(hi,max(lo,x));
end
function h=sha(path)
if ~isfile(path) && isfile([path '.m']),path=[path '.m'];end
fid=fopen(path,'rb');assert(fid>=0);cl=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);b=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(b,2)',1,[]));
end
