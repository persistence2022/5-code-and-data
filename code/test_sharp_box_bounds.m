function result=test_sharp_box_bounds(outputDirectory)
if nargin<1,error('Provide a fresh absolute output directory.');end
if isfolder(outputDirectory),error('Use a fresh output directory to preserve runs.');end
mkdir(outputDirectory);
diary(fullfile(outputDirectory,'test_log.txt'));cleanup=onCleanup(@()diary('off'));
started=char(datetime('now','TimeZone','local','Format','yyyy-MM-dd''T''HH:mm:ssXXX'));
fprintf('Started %s\nMATLAB %s\n',started,version);
Rk=90*0.2^(1/3);cases={};
G=[0 4 0 4 1 1 2;1 1 1 1 1 1 1;0 0 1 3 1 0 2;2 4 1 2 1 2 2];
A=curve([0 1 2 3 4],[0 14 81 105 180]);
[L,U,inf0]=sharp_box_bounds(A,A,G);
cases{end+1}=row('identity_exact',all(L==0 & U==0),0,0,inf0);
B=A;B.y=B.y+23;
[L,U,inf0]=sharp_box_bounds(A,B,G);
cases{end+1}=row('stress_offset_exact',all(L==0 & U==0),0,0,inf0);
A=curve([0 2],[0 224]);B=curve([0 2],[0 160]);
G=[0 2 0 2 1 0 2];[L,U,inf0]=sharp_box_bounds(A,B,G);
expected=[0 phi(224,Rk)-phi(160,Rk)];
err=max(abs([L U]-expected));scale=phi(224,Rk)+phi(160,Rk);
cases{end+1}=row('proportional_analytic',err<=2e-12*scale,err,scale,inf0);
c=1.15;A=curve([0 1],[0 c*Rk]);B=curve([0 1],[0 Rk]);
G=[0 0 .88 1 1 0 .94];[L,U,inf0]=sharp_box_bounds(A,B,G);
zstar=sqrt(3*c^3/5);
eLo=min(phi(c*.88*Rk,Rk)-phi(.88*Rk,Rk),phi(c*Rk,Rk)-phi(Rk,Rk));
eHi=1e-7*(c^3*zstar^3-zstar^5);
err=max(abs([L U]-[eLo eHi]));scale=phi(c*Rk,Rk)+phi(Rk,Rk);
pass=err<=2e-12*scale && abs(inf0.argmax(2)-zstar)<=2e-12;
cases{end+1}=row('mixed_knee_interior_edge_maximum',pass,err,scale,inf0);
interior=struct('analytic_v',zstar,'argmax',inf0.argmax,'lower',L,'upper',U, ...
    'corner_max',max(phi(c*.88*Rk,Rk)-phi(.88*Rk,Rk),phi(c*Rk,Rk)-phi(Rk,Rk)));
A=curve([0 1 2 3 4],[0 14 81 105 180]);B=curve([0 .5 1.5 2.5 4],[5 5 65 135 171]);
G=[0 4 0 4 1 1 3;0 .4 1.6 2.3 1 .2 2;1 2 1.4 3 1 1.2 2.5; ...
    0 0 0 4 1 0 2;1 3 3 3 1 2 3;2 2 2 2 1 2 2;2 4 1 2 1 2 2];
rng(71013,'twister');
for j=1:36
    u=sort(4*rand(1,2));v=sort(4*rand(1,2));
    if u(1)>v(2),tmp=u;u=v;v=tmp;end
    u0=u(1);v0=max(v(1),u0);G(end+1,:)=[u v 1 u0 v0];
end
[L,U,inf0]=sharp_box_bounds(A,B,G);
[ok,err,scale,nWitness,feasible,witnessError]=checkGrid(A,B,G,L,U,inf0,61,Rk);
cases{end+1}=row('multiknot_nonparallel_flat_grid',ok,err,scale,inf0);
[LR,UR,infR]=sharp_box_bounds(B,A,G);
err=max([abs(L+UR);abs(U+LR)]);scale=max([abs(L);abs(U);1e-30]);
cases{end+1}=row('reverse_extrema',err<=2e-12*scale,err,scale,infR);
writetable(table((1:size(G,1))',L,U,inf0.argmin(:,1),inf0.argmin(:,2), ...
    inf0.argmax(:,1),inf0.argmax(:,2),inf0.cellCount,inf0.pieceCount, ...
    inf0.stationaryCandidateCount,inf0.rootWarnings,'VariableNames', ...
    {'box','lower','upper','argmin_u','argmin_v','argmax_u','argmax_v','cells','pieces','stationary_candidates','root_warning'}), ...
    fullfile(outputDirectory,'multiknot_bounds.csv'));
A=curve([0 1 2],[0 Rk 2*Rk]);B=curve([0 1 2],[0 Rk/2 Rk]);A.factor=0;B.factor=1.25;
G=[0 2 0 2 1 0 2;0 0 1 1 1 0 1];[L,U,inf0]=sharp_box_bounds(A,B,G);
expectL=[-1.25e-7;-1.25*phi(Rk/2,Rk)];expectU=[0;expectL(2)];
err=max([abs(L-expectL);abs(U-expectU)]);scale=1.25e-7;
cases{end+1}=row('factor_zero_knee_point',err<=2e-12*scale,err,scale,inf0);
A=curve([1e9 1e9+1 1e9+2],[1e6 1e6+10 1e6+30]);
B=curve([1e9 1e9+1 1e9+2],[1e6+100 1e6+111 1e6+129]);
G=[1e9+.1 1e9+.1 1e9+.100001 1e9+.100001 1 1e9+.1 1e9+.100001];
[L,U,inf0]=sharp_box_bounds(A,B,G);d=G(3)-G(1);
expected=phi(10*d,Rk)-phi(11*d,Rk);scale=phi(10*d,Rk)+phi(11*d,Rk);
err=max(abs([L U]-expected));
cases{end+1}=row('large_offset_tiny_point_range',err<=2e-12*scale && L==U,err,scale,inf0);
A=curve([0 1 2],[0 .2*Rk .4*Rk]);B=curve([0 1 2],[0 1.25*Rk 6.25*Rk]);
B.factor=0.0000384;G=[0 0 1 2 1 0 1.5];
[L,U,inf0]=sharp_box_bounds(A,B,G);
[ok,err,scale,~,~,~]=checkGrid(A,B,G,L,U,inf0,401,Rk);
cases{end+1}=row('double_stationary_root_diagnostic',ok && any(inf0.rootWarnings),err,scale,inf0);
doubleInfo=inf0;
B.factor=B.factor*(1+1e-12);
[L,U,inf0]=sharp_box_bounds(A,B,G);
[ok,err,scale,~,~,~]=checkGrid(A,B,G,L,U,inf0,401,Rk);
cases{end+1}=row('near_double_split_roots',ok && sum(inf0.stationaryCandidateCount)>=2,err,scale,inf0);
caught=0;
try,sharp_box_bounds(A,B,[2 2 0 1 1 2 1]);catch,caught=caught+1;end
bad=A;bad.y=[0 1 -1];try,sharp_box_bounds(bad,B,G);catch,caught=caught+1;end
bad=A;bad.factor=-1;try,sharp_box_bounds(bad,B,G);catch,caught=caught+1;end
cases{end+1}=row('invalid_inputs_rejected',caught==3,3-caught,3,struct('seconds',0,'rootWarningBoxCount',0,'stationaryCandidateCount',0));
T=struct2table([cases{:}]);writetable(T,fullfile(outputDirectory,'test_cases.csv'));disp(T);
environment=struct('matlab',version,'release',version('-release'),'architecture',computer, ...
    'threads',maxNumCompThreads,'temp',tempdir,'prefdir',prefdir,'cwd',pwd, ...
    'solver_path',which('sharp_box_bounds'),'test_path',which('test_sharp_box_bounds'));
result=struct('started',started,'finished',char(datetime('now','TimeZone','local','Format','yyyy-MM-dd''T''HH:mm:ssXXX')), ...
    'passed',all(T.passed),'test_count',height(T),'failed_tests',{T.test(~T.passed)}, ...
    'multiknot_grid_witnesses',nWitness,'arg_witnesses_feasible',feasible,'max_arg_witness_error',witnessError, ...
    'interior_edge_example',interior,'double_root_info',doubleInfo,'environment',environment, ...
    'qualification','Numerical tests and theorem-based characterization; no machine outward enclosure claim.');
writeJSON(fullfile(outputDirectory,'test_result.json'),result);
assert(result.passed,'One or more checks failed; preserve this run.');
end
function C=curve(x,y)
C=struct('x',x(:),'y',y(:),'factor',1);
end
function d=phi(r,Rk)
z=r/Rk;d=1e-7*z.^3;i=z<1;d(i)=1e-7*z(i).^5;
end
function h=refValue(A,B,u,v,Rk)
ra=interp1(A.x,A.y,v,'linear')-interp1(A.x,A.y,u,'linear');
rb=interp1(B.x,B.y,v,'linear')-interp1(B.x,B.y,u,'linear');
h=A.factor*phi(ra,Rk)-B.factor*phi(rb,Rk);
end
function [ok,err,scale,nWitness,feasible,witnessError]=checkGrid(A,B,G,L,U,inf0,n,Rk)
err=0;scale=1e-30;nWitness=0;feasible=true;witnessError=0;
for j=1:size(G,1)
    [u,v]=ndgrid(linspace(G(j,1),G(j,2),n),linspace(G(j,3),G(j,4),n));
    good=u<=v;u=u(good);v=v(good);h=refValue(A,B,u,v,Rk);
    nWitness=nWitness+numel(h);scale=max([scale;abs(h)]);
    err=max([err;L(j)-h;h-U(j)]);
    W=[inf0.argmin(j,:);inf0.argmax(j,:)];
    feasible=feasible && all(W(:,1)>=G(j,1) & W(:,1)<=G(j,2) & W(:,2)>=G(j,3) & W(:,2)<=G(j,4) & W(:,1)<=W(:,2));
    hh=refValue(A,B,W(:,1),W(:,2),Rk);
    witnessError=max([witnessError;abs(hh-[L(j);U(j)])]);
end
ok=feasible && err<=5e-12*scale && witnessError<=2e-12*scale;
end
function r=row(test,passed,err,scale,info)
r=struct('test',test,'passed',logical(passed),'absolute_error',err,'scale',scale, ...
    'relative_error',err/max(scale,1e-300),'seconds',info.seconds, ...
    'root_warning_boxes',info.rootWarningBoxCount,'stationary_candidates',sum(info.stationaryCandidateCount));
end
function writeJSON(path,obj)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);c=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',jsonencode(obj,PrettyPrint=true));
end
