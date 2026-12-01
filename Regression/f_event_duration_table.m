function T_dur = f_event_duration_table (FIT)
nCells = numel (FIT);
Duration       = [];
EventType = {};
Neuron    = [];
for i = 1:nCells
    % Single AP
    y = FIT{i}.SingleAP.time(:);
    y = y(isfinite(y));
    Duration = [Duration; y];
    EventType = [EventType; repmat({'SingleAP'},numel(y),1)];
    Neuron = [Neuron; repmat(i,numel(y),1)];
    % Burst
    y = FIT{i}.burstAPs.time(:);
    y = y(isfinite(y));

    Duration = [Duration; y];
    EventType = [EventType; repmat({'Burst'},numel(y),1)];
    Neuron = [Neuron; repmat(i,numel(y),1)];
    % Plateau
    y = FIT{i}.plateau.time(:);
    y = y(isfinite(y));
    Duration = [Duration; y];
    EventType = [EventType; repmat({'Plateau'},numel(y),1)];
    Neuron = [Neuron; repmat(i,numel(y),1)];
end

T_dur = table(Duration, ...
    categorical(EventType), ...
    categorical(Neuron), ...
    'VariableNames',{'Duration','EventType','Neuron'});

T_dur.EventType = reordercats( ...
    T_dur.EventType, ...
    {'SingleAP','Burst','Plateau'});
end