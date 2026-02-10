function resamp = f_resample(signal,Cal_sig)

% RESAMPLE signal
n_Cal_sig = numel(Cal_sig);
% Choose p/q so ceil(numel(x_fast)*p/q) ~= N_target
[p,q] = rat((n_Cal_sig)/(numel(signal)));   % ratio of intervals
resam_signal  = resample(signal, p, q);                % includes anti-alias filter
% Enforce exact size
resamp = resam_signal(1:n_Cal_sig);
end