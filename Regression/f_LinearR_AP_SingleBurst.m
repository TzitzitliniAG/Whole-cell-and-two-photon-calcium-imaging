function Table_AP = f_LinearR_AP_SingleBurst(FIT)
% f_LinearR_AP_SingleBurst
% Build an event-level table for AP number vs calcium amplitude
% using Single-AP + Burst-AP events only.
%
% Required fields in FIT{i}:
%   FIT{i}.rows_single_AP
%   FIT{i}.rowsBurst_AP
%   FIT{i}.x_APs
%   FIT{i}.y
%
% Output table variables:
%   Amp, APs, Neuron, EventType

nCells = numel(FIT);

Amp_AP    = [];
N_AP      = [];
Neuron_AP = [];
Type_AP   = {};

for i = 1:nCells

    % Single-AP events
    rowsSingle = FIT{i}.rows_single_AP(:);

    rowsSingle = rowsSingle( ...
        rowsSingle >= 1 & ...
        rowsSingle <= numel(FIT{i}.x_APs) & ...
        rowsSingle <= numel(FIT{i}.y));

    x = FIT{i}.x_APs(rowsSingle);
    y = FIT{i}.y(rowsSingle);

    good = isfinite(x) & isfinite(y);
    x = x(good);
    y = y(good);

    N_AP      = [N_AP; x(:)];
    Amp_AP    = [Amp_AP; y(:)];
    Neuron_AP = [Neuron_AP; repmat(i,numel(x),1)];
    Type_AP   = [Type_AP; repmat({'SingleAP'},numel(x),1)];

    % Burst-AP events
    rowsBurst = FIT{i}.rowsBurst_AP(:);

    rowsBurst = rowsBurst( ...
        rowsBurst >= 1 & ...
        rowsBurst <= numel(FIT{i}.x_APs) & ...
        rowsBurst <= numel(FIT{i}.y));

    x = FIT{i}.x_APs(rowsBurst);
    y = FIT{i}.y(rowsBurst);

    good = isfinite(x) & isfinite(y);
    x = x(good);
    y = y(good);

    N_AP      = [N_AP; x(:)];
    Amp_AP    = [Amp_AP; y(:)];
    Neuron_AP = [Neuron_AP; repmat(i,numel(x),1)];
    Type_AP   = [Type_AP; repmat({'Burst'},numel(x),1)];

end

Table_AP = table( ...
    Amp_AP, ...
    N_AP, ...
    categorical(Neuron_AP), ...
    categorical(Type_AP), ...
    'VariableNames', ...
    {'Amp','APs','Neuron','EventType'});

end
