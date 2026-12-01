function [spike_time, APs_per_frame, APs_gauss, spike_onset, dVdt,isi,inst_freq,st] = ...
    f_spikes_dVdt_TA(recording, dVdt_th, FPS_V, smooth_win)
% f_spikes_dVdt_TA
%
% Detect action potentials using a dV/dt threshold.
%
% INPUTS
% recording   : membrane voltage trace [mV]
% dVdt_th     : dV/dt threshold [mV/ms], e.g. 20
% FPS_V       : sampling frequency [Hz], e.g. 10000
% smooth_win  : Gaussian smoothing window [ms], e.g. 100
%
% OUTPUTS
% spike_time    : sample index of AP peak
% APs_per_frame : binary vector (1 at each AP peak)
% APs_gauss     : Gaussian-smoothed spike vector
% spike_onset   : sample index where dV/dt crosses threshold
% dVdt          : derivative of voltage [mV/ms]

%% ---------------------------------------------------------
%  Parameters
% ---------------------------------------------------------
refractory_ms = 2;     % Minimum interval between APs
peak_window_ms = 2;    % Search for AP peak within 2 ms after onset
deriv_smooth_ms = 0.3; % Light smoothing before derivative
%% ---------------------------------------------------------
%  Organize voltage signal
% --------------------------------------------------------
recording = recording(:);
N = length(recording);
dt_ms = 1000 / FPS_V;       % sample duration [ms]

%% ---------------------------------------------------------
%  Light smoothing before calculating dV/dt% ----------------------------------------------------------
smooth_samples = round(deriv_smooth_ms / dt_ms);

smooth_samples = max(smooth_samples,1);

if smooth_samples > 1
    V_smooth = movmean(recording, smooth_samples);
else
    V_smooth = recording;
end

%% ---------------------------------------------------------
%  Calculate dV/dt
%%  Units:
%       voltage = mV
%       dt      = ms
% ----------------------------------------------------------
dVdt = [0; diff(V_smooth)] / dt_ms;

%% ---------------------------------------------------------
%  Detect positive threshold crossings
%%  We specifically detect the transition:
%%       dV/dt < threshold
%             to
%       dV/dt >= threshold
% ----------------------------------------------------------
crossings = find( ...
    dVdt(1:end-1) < dVdt_th & ...
    dVdt(2:end)   >= dVdt_th) + 1;

%% ---------------------------------------------------------
%  Apply refractory period
%  This prevents multiple detections of the same AP.
% ----------------------------------------------------------
refractory_samples = round(refractory_ms / dt_ms);
spike_onset = [];

for i = 1:length(crossings)

    if isempty(spike_onset)

        spike_onset = crossings(i);

    elseif crossings(i) - spike_onset(end) >= refractory_samples

        spike_onset(end+1,1) = crossings(i);
    end
end

%% ---------------------------------------------------------
%  Find AP peak following each dV/dt-defined onset
%%  This makes "spike_time" comparable to your original
%  Get_Frequency function, which uses the AP maximum.
% ----------------------------------------------------------
peak_window_samples = round(peak_window_ms / dt_ms);

spike_time = zeros(length(spike_onset),1);

for i = 1:length(spike_onset)

    idx_start = spike_onset(i);

    idx_end = min( ...
        idx_start + peak_window_samples, ...
        N);

    [~,local_max] = max(recording(idx_start:idx_end));

    spike_time(i) = idx_start + local_max - 1;
    st(i) = spike_time(i)/FPS_V; 
end

isi = diff(st);                       % Inter-Spike Interval
Freq = 1./isi; % Get the frequency

b = zeros(1,1);
isi = [b isi];
inst_freq = [b Freq];
%% ---------------------------------------------------------
%  Binary AP vector
% ----------------------------------------------------------
APs_per_frame = zeros(N,1);
APs_per_frame(spike_time) = 1;
%% ---------------------------------------------------------
%  Gaussian smoothing
% ----------------------------------------------------------
frame_dur = 1000/FPS_V;     % ms
APs_gauss = f_smooth_gauss( ...
    APs_per_frame', ...
    smooth_win/frame_dur);
APs_gauss = APs_gauss * 1000;
end