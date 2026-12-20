function y=fatigue_phi(r)
assert(all(r>=-1e-12,'all'));r=max(0,r);rk=90*.2^(1/3);
y=(r/rk).^5/1e7;hi=r>=rk;y(hi)=(r(hi)/90).^3/2e6;
end
