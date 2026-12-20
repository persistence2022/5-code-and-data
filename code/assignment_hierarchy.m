function L=assignment_hierarchy(S,method,budget)
x=S.cy(:,1:2);w=S.cy(:,3);
if strcmp(method,'decision')
 data=zeros(size(w,1),4);
 for j=1:2
  b=S.curves(6*j-5);
  [v,g]=damage_values(b,S.cy);
  assert(b.beta==1 && v>0)
  for k=1:2
   a=S.curves(6*j-5+6-2*k);
   assert(abs(a.beta-(.4+.2*k))<1e-12)
   [~,s]=damage_values(a,S.cy);
   data(:,2*j-2+k)=(s-g)/v;
  end
 end
else
 assert(strcmp(method,'geometry'));data=[];
end
span=max(x,[],1)-min(x,[],1);assert(all(span>0))
N=max(budget);L=cell(size(budget));I=cell(N,1);I{1}=(1:size(x,1))';
q=-inf(N,1);q(1)=priority(I{1});
for n=2:N
 [top,j]=max(q);assert(top>0)
 ix=I{j};[~,axisid]=max((max(x(ix,:),[],1)-min(x(ix,:),[],1))./span);
 [sorted,order]=sort(x(ix,axisid));v=ix(order);
 p=cumsum(w(v));k=find(p>=p(end)/2,1);
 choices=find(diff(sorted)>0);[~,r]=min(abs(choices-k));split=choices(r);
 I{j}=v(1:split);I{n}=v(split+1:end);
 q(j)=priority(I{j});q(n)=priority(I{n});
 if ismember(n,budget)
  z=zeros(size(w));
  for b1=1:n,z(I{b1})=b1;end
  assert(all(z>0))
  L{budget==n}=z;
 end
end
 function score=priority(ix)
  if numel(ix)<2,score=-Inf;return,end
  if isempty(data)
   r=max((max(x(ix,:),[],1)-min(x(ix,:),[],1))./span);
  else
   r=max(max(data(ix,:),[],1)-min(data(ix,:),[],1));
  end
  score=r*sum(w(ix));
 end
end
