function corner_extrema(output_dir)
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
if nargin~=1 || isfolder(output_dir) || isfile(output_dir)
    error('Supply a new output directory.');
end
addpath(fullfile(root,'code'));
study=load_study_inputs(root);
source=fullfile(root,'results','preload_analysis');
cases=readtable(fullfile(source,'query_results.csv'),'TextType','string');
rows=cell(height(cases)*5,1);
j=0;
for i=1:height(cases)
    id=cases.case_id(i);
    group=load(fullfile(source,"case_"+id+".mat"),'G');
    G=group.G;
    same=[study.curves.hotspot]==cases.hotspot(i);
    A=study.curves(same & [study.curves.beta]==cases.beta_A(i));
    B=study.curves(same & [study.curves.beta]==cases.beta_B(i));
    assert(isscalar(A) && isscalar(B) && size(G,1)==cases.boxes(i));
    for radius=[0,0.0005,-0.0005,0.001,-0.001]
        AR=A; BR=B;
        AR.y=A.y*(1-radius);
        BR.y=B.y*(1+radius);
        [lo,hi]=sharp_box_bounds(AR,BR,G);
        q=interval_bounds(AR,BR,G);
        lower=G(:,5)'*lo-q.padding;
        upper=G(:,5)'*hi+q.padding;
        if radius==0
            delta=max(abs([lower-cases.sharp_lower(i),upper-cases.sharp_upper(i)]));
            assert(delta<=1e-10*(cases.direct_A(i)+cases.direct_B(i)));
        end
        j=j+1;
        rows{j}=struct('case_id',id,'signed_radius',radius,'padding',q.padding,...
                       'lower',lower,'upper',upper);
    end
end
mkdir(output_dir);
writetable(struct2table([rows{:}]),fullfile(output_dir,'corner_extrema.csv'));
end

