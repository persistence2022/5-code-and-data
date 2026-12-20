function validate_joint_bounds(root,out)
assert(nargin==2 && isfolder(root) && isfolder(out));
addpath(fullfile(root,'code'),fullfile(root,'code','comparison'));maxNumCompThreads(8);
D=load_study_inputs(root);T=readtable(fullfile(out,'joint_information_scale.csv'),'TextType','string');
rr={};n=0;
for k=1:height(T)
 z=load(fullfile(root,'results','preload_analysis',sprintf('archive_%s_%d.mat',T.builder(k),T.cells(k))),'G');G=z.G;
 A=D.curves([D.curves.hotspot]==T.hotspot(k) & abs([D.curves.beta]-.5)<1e-12);B=D.curves([D.curves.hotspot]==T.hotspot(k) & abs([D.curves.beta]-1)<1e-12);
 for corner=[-1,1]
  AC=A;BC=B;AC.y=A.y*(1+corner*T.epsilon(k));BC.y=B.y*(1-corner*T.epsilon(k));
  [lo,hi,info]=sharp_box_bounds(AC,BC,G);
  Q=interval_bounds(AC,BC,G);boundScale=max(Q.scale/sum(G(:,5)),realmin);
  maxWitness=0;
  for i=0:4
   for j=0:4
    u=G(:,1)+(G(:,2)-G(:,1))*i/4;v=G(:,3)+(G(:,4)-G(:,3))*j/4;m=u<=v;
    fa=fatigue_phi(response_range(AC,u(m),v(m)));fb=fatigue_phi(response_range(BC,u(m),v(m)));h=fa-fb;
    ev=max([lo(m)-h,h-hi(m),zeros(size(h))],[],2)./max(fa+fb,realmin);maxWitness=max(maxWitness,max(ev));
   end
  end
  flag=find(info.rootWarnings>0);err=0;
  if ~isempty(flag)
   [fl,fu]=sharp_box_bounds_full_degree(AC,BC,G(flag,:));
   err=max(abs([fl-lo(flag);fu-hi(flag)]))/boundScale;
  end
  assert(maxWitness<=1e-10 && err<=1e-10);
  n=n+1;rr{n}=struct('builder',T.builder(k),'cells',T.cells(k),'hotspot',T.hotspot(k),'epsilon',T.epsilon(k),'corner',corner,'flagged_cells',numel(flag),'max_witness_normalized_violation',maxWitness,'max_full_degree_error_over_average_component_upper',err);
  writetable(struct2table([rr{:}]),fullfile(out,'joint_local_and_flagged_checks.csv'));
 end
end
V=struct2table([rr{:}]);s=struct('passed',true,'corner_computations',height(V),'flagged_cell_occurrences',sum(V.flagged_cells),'maximum_witness_violation',max(V.max_witness_normalized_violation),'maximum_flagged_full_degree_difference',max(V.max_full_degree_error_over_average_component_upper),'criterion',1e-10,'scope','Feasible 5-by-5 grids in all cells. The full-degree solver uses the same edge partition for all cells with root warnings in the reduced solver.');
write_json(fullfile(out,'joint_local_validation_summary.json'),s);disp(s);
end
