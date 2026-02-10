function [x,y] = clean_nan (avg_freq,Ca_amp_per_burst)
% Find rows without NaN
data = [avg_freq Ca_amp_per_burst];
valid_rows = all(~isnan(data), 2);

% Filter x and y
x = avg_freq(valid_rows);
y = Ca_amp_per_burst(valid_rows);

end