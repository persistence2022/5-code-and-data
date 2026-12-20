function [d,f]=damage_values(c,cy)
r=response_range(c,cy(:,1),cy(:,2));
assert(all(isfinite(r)) && all(r>=-1e-12));f=fatigue_phi(r);
if isfield(c,'factor'),validateattributes(c.factor,{'numeric'},{'scalar','real','finite','nonnegative'});f=f*double(c.factor);end
d=sum(cy(:,3).*f);
end
