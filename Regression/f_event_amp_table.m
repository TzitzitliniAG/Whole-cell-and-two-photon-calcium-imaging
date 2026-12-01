function T_amp = f_event_amp_table (FIT)
nCells = numel (FIT);
Amp       = [];
EventType = {};
Neuron    = [];
for i = 1:nCells
    % Single AP
    y = FIT{i}.SingleAP.amp(:);
    y = y(isfinite(y));
    Amp = [Amp; y];
    EventType = [EventType; repmat({'SingleAP'},numel(y),1)];
    Neuron = [Neuron; repmat(i,numel(y),1)];
    % Burst
    y = FIT{i}.burstAPs.amp(:);
    y = y(isfinite(y));

    Amp = [Amp; y];
    EventType = [EventType; repmat({'Burst'},numel(y),1)];
    Neuron = [Neuron; repmat(i,numel(y),1)];
    % Plateau
    y = FIT{i}.plateau.amp(:);
    y = y(isfinite(y));
    Amp = [Amp; y];
    EventType = [EventType; repmat({'Plateau'},numel(y),1)];
    Neuron = [Neuron; repmat(i,numel(y),1)];
end

T_amp = table(Amp, ...
    categorical(EventType), ...
    categorical(Neuron), ...
    'VariableNames',{'Amp','EventType','Neuron'});

T_amp.EventType = reordercats( ...
    T_amp.EventType, ...
    {'SingleAP','Burst','Plateau'});
end