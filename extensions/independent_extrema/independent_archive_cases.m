function [C,selection,files]=independent_archive_cases(root)
base=independent_cases(root);A1=base(37).A;
meta=jsondecode(fileread(fullfile(root,'data','source_metadata.json')));curves=cell(numel(meta.pre),1);
for k=1:numel(meta.pre)
 z=meta.curves(meta.pre(k));curves{k}=struct('x',z.x(:),'y',z.y(:)*sign(z.y(end)-z.y(1))*z.stressFactor,'factor',1);
end
C=base([]);selection=struct([]);files={};n=0;
for method={'geometry','decision'}
 for budget=[128 512]
  path=fullfile(root,'results','preload_analysis',sprintf('archive_%s_%d.mat',method{1},budget));files{end+1}=path;z=load(path,'G');G=z.G;
  eligible=find(G(:,2)>G(:,1)&G(:,4)>G(:,3));assert(~isempty(eligible));chosen=eligible([1 ceil(numel(eligible)/2)]);
  for j=1:2
   n=n+1;if j==1,A=curves{6};B=curves{1};B.factor=1.005;hotspot=1;threshold=.5;
   else,A=curves{12};B=curves{7};B.factor=.995;hotspot=2;threshold=-.5;end
   id=sprintf('supp_%s_%d_row%04d',method{1},budget,chosen(j));
   C(n)=struct('id',id,'group','supplemental_archive','A',A,'B',B,'G',G(chosen(j),:),'analytic',[nan nan]);
   s=struct('case_id',string(id),'source_file',string(path),'archive_method',string(method{1}),'budget',budget, ...
    'eligible_nondegenerate_rows',numel(eligible),'selected_row',chosen(j),'selection_position',j,'hotspot_index',hotspot, ...
    'preload_A',.5,'preload_B',1,'threshold_percent',threshold);
   if n==1,selection=s;else,selection(n)=s;end
  end
 end
end
selection=struct2table(selection);assert(numel(C)==8);
end
