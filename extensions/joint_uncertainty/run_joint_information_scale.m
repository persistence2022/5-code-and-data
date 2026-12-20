function run_joint_information_scale(root,out)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
if nargin<2,out=fullfile(root,'results','joint_information_scale_new');end
assert(isfolder(fullfile(root,'data')) && isfolder(fullfile(root,'code')));
assert(~isfolder(out),'Choose a new output directory.');
mkdir(out);
addpath(fullfile(root,'code'));
maxNumCompThreads(8);
diary(fullfile(out,'joint_information_scale.log'));
cleanup=onCleanup(@()diary('off'));
D=load_study_inputs(root);
formal=readtable(fullfile(root,'results','preload_analysis','query_results.csv'),'TextType','string');
rows={};k=0;
for builder=["geometry","decision"]
 for budget=[128,2048]
  z=load(fullfile(root,'results','preload_analysis',sprintf('archive_%s_%d.mat',builder,budget)),'G');G=z.G;
  for hotspot=["TC1-18","TC2-18"]
   A=D.curves([D.curves.hotspot]==hotspot & abs([D.curves.beta]-.5)<1e-12);
   B=D.curves([D.curves.hotspot]==hotspot & abs([D.curves.beta]-1)<1e-12);
   DA=damage_values(A,D.cy);DB=damage_values(B,D.cy);scale=DA+DB;
   for uncertainty=[0,.0005,.001]
    t=tic;Al=A;Al.y=A.y*(1-uncertainty);Ah=A;Ah.y=A.y*(1+uncertainty);
    Bl=B;Bl.y=B.y*(1-uncertainty);Bh=B;Bh.y=B.y*(1+uncertainty);
    [ll,~,il]=sharp_box_bounds(Al,Bh,G);[~,uu,iu]=sharp_box_bounds(Ah,Bl,G);
    ql=interval_bounds(Al,Bh,G);qu=interval_bounds(Ah,Bl,G);
    lower=G(:,5)'*ll-ql.padding;upper=G(:,5)'*uu+qu.padding;
    dl=damage_values(Al,D.cy)-damage_values(Bh,D.cy);du=damage_values(Ah,D.cy)-damage_values(Bl,D.cy);
    maxViolation=max([lower-dl,du-upper,0])/scale;
    cornerViolation=0;
    for sa=linspace(1-uncertainty,1+uncertainty,5)
     for sb=linspace(1-uncertainty,1+uncertainty,5)
      AC=A;AC.y=A.y*sa;BC=B;BC.y=B.y*sb;
      value=damage_values(AC,D.cy)-damage_values(BC,D.cy);
      cornerViolation=max(cornerViolation,max([dl-value,value-du,0])/scale);
     end
    end
    baselineDiff=0;
    if uncertainty==0
     key=sprintf('%s_%d_h%d_b50_100',builder,budget,1+(hotspot=="TC2-18"));
     old=formal(formal.case_id==string(key),:);assert(height(old)==1);
     baselineDiff=max(abs([lower-old.sharp_lower,upper-old.sharp_upper]))/scale;
    end
    assert(maxViolation<=1e-10 && cornerViolation<=1e-10 && baselineDiff<=1e-10);
    k=k+1;rows{k}=struct('builder',builder,'cells',budget,'hotspot',hotspot,'epsilon',uncertainty,'epsilon_pct',100*uncertainty,'nominal_change_pct',100*(DA-DB)/DB,'lower_pct_DB',100*lower/DB,'upper_pct_DB',100*upper/DB,'full_measure_lower_pct_DB',100*dl/DB,'full_measure_upper_pct_DB',100*du/DB,'archive_resolved',lower>0||upper<0,'full_measure_resolved',dl>0||du<0,'containment_violation',maxViolation,'scale_corner_violation',cornerViolation,'baseline_difference',baselineDiff,'root_warning_boxes_lower',sum(il.rootWarnings>0),'root_warning_boxes_upper',sum(iu.rootWarnings>0),'seconds',toc(t));
    writetable(struct2table([rows{:}]),fullfile(out,'joint_information_scale.csv'));
    fprintf('%d %s %d %s eps=%g archive=[%.8g,%.8g] direct=[%.8g,%.8g]\n',k,builder,budget,hotspot,uncertainty,100*lower/DB,100*upper/DB,100*dl/DB,100*du/DB);
   end
  end
 end
end
T=struct2table([rows{:}]);
summary=struct('passed',true,'rows',height(T),'matlab',version,'release',version('-release'),'threads',maxNumCompThreads,'aggregate_tolerance',1e-10,'max_containment_violation',max(T.containment_violation),'max_scale_corner_violation',max(T.scale_corner_violation),'max_baseline_difference',max(T.baseline_difference),'exploratory',true,'physical_uncertainty_calibrated',false);
write_json(fullfile(out,'joint_information_scale_summary.json'),summary);
disp(summary);
end
