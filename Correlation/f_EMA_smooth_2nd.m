%Tzitzitlini Alejandre ---- last update 2/10/2026
function [smoothed,resamp_smoothed,resamp_time,resamp_calcium] = f_EMA_smooth_2nd(binary_signal,Cal_sig,fc,time_voltage,time_calcium)
% Exponential Moving Average (EMA) — "One-Sided" Smoothing
fs = 10000;       % Sampling frequency in Hz
%fc = 0.1;         % Cut-off frequency in Hz 0.3

[b, a] = butter(2, fc/(fs/2), 'low'); 
smoothed = filter(b, a, binary_signal); % 10 kHz signal as a column vector
 
% RESAMPLE Smooth plateau signal-----------------------------------
% Last time value in voltage
target = time_voltage(end);
% Find closest value
[~, idx] = min(abs(time_calcium - target));

n_Cal_sig = numel(Cal_sig(1:idx));
resamp_time = time_calcium(:,1:idx);
resamp_calcium = Cal_sig(1:idx,:);

% Choose p/q so ceil(numel(x_fast)*p/q) ~= N_target
[p,q] = rat((n_Cal_sig)/(numel(smoothed)));   % ratio of intervals
smoothed_r   = resample(smoothed, p, q);                % includes anti-alias filter
% Enforce exact size
resamp_smoothed = smoothed_r(1:n_Cal_sig);
end


