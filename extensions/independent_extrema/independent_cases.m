function C=independent_cases(root)
rk=90*0.2^(1/3);C=struct('id',{},'group',{},'A',{},'B',{},'G',{},'analytic',{});
A=curve([0 1 2 3 4],[0 14 81 105 180]);
C(end+1)=item('identity','analytic',A,A,[0 4 0 4],[0 0]);
A=curve([0 2],[0 224]);B=curve([0 2],[0 160]);
C(end+1)=item('proportional','analytic',A,B,[0 2 0 2],[0 phi(224)-phi(160)]);
A=curve([0 1],[0 1.15*rk]);B=curve([0 1],[0 rk]);z=sqrt(3*1.15^3/5);
hi=1e-7*(1.15^3*z^3-z^5);lo=min(phi(1.15*.88*rk)-phi(.88*rk),phi(1.15*rk)-phi(rk));
C(end+1)=item('mixed_knee_edge','analytic',A,B,[0 0 .88 1],[lo hi]);
C(end+1)=item('mixed_knee_ridge','analytic',A,B,[0 1 0 1],[0 hi]);
A=curve([0 1 2 3 4],[0 14 81 105 180]);B=curve([0 .5 1.5 2.5 4],[5 5 65 135 171]);
C(end+1)=item('knots_flats','adversarial',A,B,[0 4 0 4],[nan nan]);
B=A;B.y=B.y*(1+1e-8);C(end+1)=item('near_cancel_1e8','adversarial',A,B,[0 4 0 4],[nan nan]);
B=A;B.y=B.y*(1+1e-12);C(end+1)=item('near_cancel_1e12','adversarial',A,B,[0 4 0 4],[nan nan]);
A=curve([0 1 2],[0 rk 2*rk]);B=curve([0 1 2],[0 rk/2 rk]);A.factor=0;B.factor=1.25;
C(end+1)=item('zero_factor','analytic',A,B,[0 2 0 2],[-1.25e-7 0]);
C(end+1)=item('point_at_knee','analytic',A,B,[0 0 2 2],[-1.25e-7 -1.25e-7]);
A=curve([1e9 1e9+1 1e9+2],[1e6 1e6+10 1e6+30]);B=curve([1e9 1e9+1 1e9+2],[1e6+100 1e6+111 1e6+129]);
g=[1e9+.1 1e9+.1 1e9+.100001 1e9+.100001];e=phi(10*(g(3)-g(1)))-phi(11*(g(3)-g(1)));
C(end+1)=item('large_offset_tiny_range','analytic',A,B,g,[e e]);
A=curve([0 1 2],[0 .2*rk .4*rk]);B=curve([0 1 2],[0 1.25*rk 6.25*rk]);B.factor=.0000384;
C(end+1)=item('double_root_edge','adversarial',A,B,[0 0 1 2],[nan nan]);B.factor=B.factor*(1+1e-12);
C(end+1)=item('near_double_root_edge','adversarial',A,B,[0 0 1 2],[nan nan]);
boxes=[0 1 0 1;.05 .45 .55 .95;.2 .8 .3 .9];
for n=[2 4 8 16]
 x=(0:n)'/n; sx=(0.25+abs(sin((1:n)'*1.37)));sy=(.18+abs(cos((1:n)'*.91)));
 A=curve(x,[0;cumsum(sx)]/sum(sx)*3.6*rk);B=curve(x,[0;cumsum(sy)]/sum(sy)*3.2*rk);
 for j=1:3,C(end+1)=item(sprintf('segments_%02d_box_%d',n,j),'generated',A,B,boxes(j,:),[nan nan]);end
end
J=jsondecode(fileread(fullfile(root,'verification','mathematical_benchmarks','test_cases.json')));
for k=1:8:89
 A=curve(J(k).A.x,J(k).A.y);B=curve(J(k).B.x,J(k).B.y);A.factor=J(k).A.factor;B.factor=J(k).B.factor;
 C(end+1)=item(sprintf('indexed_%03d',k),'indexed',A,B,J(k).G(1:4),[nan nan]);
end
meta=jsondecode(fileread(fullfile(root,'data','source_metadata.json')));curves=cell(numel(meta.pre),1);
for k=1:numel(meta.pre)
 z=meta.curves(meta.pre(k));curves{k}=curve(z.x,z.y(:)*sign(z.y(end)-z.y(1))*z.stressFactor);
end
sz=jsondecode(fileread(fullfile(root,'data','original_geometry_shape.json')));
f=fopen(fullfile(root,'data','original_geometry.bin'),'r','ieee-le');cl=onCleanup(@()fclose(f));G=fread(f,[sz(2) sz(1)],'double')';
rows=round(linspace(1,size(G,1),4));pairs=[1 2;1 numel(curves)];
for p=1:2
 for j=1:4
  C(end+1)=item(sprintf('archive_pair%d_row%05d',p,rows(j)),'archive',curves{pairs(p,1)},curves{pairs(p,2)},G(rows(j),1:4),[nan nan]);
 end
end
assert(numel(C)==44);
end
function C=curve(x,y),C=struct('x',x(:),'y',y(:),'factor',1);end
function r=item(id,group,A,B,g,analytic)
g=g(:)';r=struct('id',id,'group',group,'A',A,'B',B,'G',[g 1 g(1) max(g(1),g(3))],'analytic',analytic);
end
function v=phi(r)
z=r/(90*.2^(1/3));if z<1,v=1e-7*z^5;else,v=1e-7*z^3;end
end
