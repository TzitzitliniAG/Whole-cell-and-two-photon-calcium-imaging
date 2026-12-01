
function z = f_fisherTransform(r)
z = NaN(size(r));
valid = isfinite(r);
rClamped = max(min(r(valid),1-1e-6),-1+1e-6);
z(valid) = atanh(rClamped);
end