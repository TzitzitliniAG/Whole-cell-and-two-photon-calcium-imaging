function r = f_getCorrelations(x, inputLabel)
if isstruct(x) && isscalar(x) && isfield(x,'corr_EMA')
    r = x.corr_EMA;
elseif isnumeric(x) && isvector(x)
    r = x;
else
    error('f_corr_table3:InvalidInput', ...
        '%s must be a numeric vector or struct containing .corr_EMA.',inputLabel);
end
if ~isnumeric(r) || ~isvector(r) || ~isreal(r) || isempty(r)
    error('f_corr_table3:InvalidCorrelation', ...
        '%s.corr_EMA must be a nonempty real numeric vector.',inputLabel);
end
r = double(r(:));
if any(isinf(r) | abs(r) > 1)
    error('f_corr_table3:CorrelationOutOfRange', ...
        '%s has a nonfinite/infinite or out-of-range Pearson correlation.',inputLabel);
end
end