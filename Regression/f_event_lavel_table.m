function T = f_event_lavel_table (FIT) 
nCells = numel(FIT);
Amp      = [];
Duration = [];
APs      = [];
Neuron   = [];

for i = 1:nCells

    hw = FIT{i}.x_halfwidth(:);
    ap = FIT{i}.x_APs(:);
    y  = FIT{i}.y(:);

    % Make sure these really correspond event-by-event
    if ~(length(hw) == length(ap) && length(ap) == length(y))
        error('Neuron %d: x_halfwidth, x_APs and y have different lengths',i)
    end
    good = isfinite(hw) & isfinite(ap) & isfinite(y);
    hw = hw(good);
    ap = ap(good);
    y  = y(good);

    Duration = [Duration; hw];
    APs      = [APs; ap];
    Amp      = [Amp; y];
    Neuron = [Neuron; repmat(i,length(y),1)];

end

T = table(...
    Amp,...
    Duration,...
    APs,...
    categorical(Neuron),...
    'VariableNames',...
    {'Amp','Duration','APs','Neuron'});

end