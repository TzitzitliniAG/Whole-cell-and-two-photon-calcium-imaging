%Tzitzitlini Alejandre ---- last update 2/10/2026
function [smoothed, resamp_smoothed] = f_EMA_smooth(binary_signal,Cal_sig,fc)
% Exponential Moving Average (EMA) — "One-Sided" Smoothing
fs = 10000;       % Sampling frequency in Hz
%fc = 0.1;         % Cut-off frequency in Hz 0.3

[b, a] = butter(2, fc/(fs/2), 'low'); 
smoothed = filter(b, a, binary_signal); % your 10 kHz signal as a column vector

% RESAMPLE Smooth plateau signal
n_Cal_sig = numel(Cal_sig);
% Choose p/q so ceil(numel(x_fast)*p/q) ~= N_target
[p,q] = rat((n_Cal_sig)/(numel(smoothed)));   % ratio of intervals
smoothed_r   = resample(smoothed, p, q);                % includes anti-alias filter
% Enforce exact size
resamp_smoothed = smoothed_r(1:n_Cal_sig);
end