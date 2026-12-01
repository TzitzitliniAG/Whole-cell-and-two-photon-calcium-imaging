function Table_AP = f_LinearR_AP (FIT)
nCells = numel(FIT);
Amp_AP = [];
N_AP   = [];
Neuron_AP = [];
Type_AP = {};

    for i = 1:nCells
        % -------------------------
        % Burst AP events
        % --------------------------
        rowsBurst = FIT{i}.rowsBurst_AP;
        % Remove invalid indices if needed
        rowsBurst = rowsBurst( ...
            rowsBurst >= 1 & ...
            rowsBurst <= length(FIT{i}.x_APs));
    
        x = FIT{i}.x_APs(rowsBurst);
        y = FIT{i}.y(rowsBurst);
    
        good = isfinite(x) & isfinite(y);
        x = x(good);
        y = y(good);
    
        N_AP   = [N_AP; x(:)];
        Amp_AP = [Amp_AP; y(:)];
    
        Neuron_AP = [Neuron_AP; ...
            repmat(i,length(x),1)];
    
        Type_AP = [Type_AP; ...
            repmat({'Burst'},length(x),1)];
        % -------------------------
        % Plateau events
        % --------------------------
        rowsPlateau = FIT{i}.rows_plateau(:);
    
        rowsPlateau = rowsPlateau( ...
            rowsPlateau >= 1 & ...
            rowsPlateau <= length(FIT{i}.x_APs));
    
        x = FIT{i}.x_APs(rowsPlateau);
        y = FIT{i}.y(rowsPlateau);
    
        good = isfinite(x) & isfinite(y);
    
        x = x(good);
        y = y(good);
    
        N_AP   = [N_AP; x(:)];
        Amp_AP = [Amp_AP; y(:)];
    
        Neuron_AP = [Neuron_AP; repmat(i,length(x),1)];
    
        Type_AP = [Type_AP; repmat({'Plateau'},length(x),1)];
    end
%% Build table
Table_AP = table(Amp_AP,N_AP, ...
    categorical(Neuron_AP), ...
    categorical(Type_AP), ...
    'VariableNames', ...
    {'Amp','APs','Neuron','EventType'});
end