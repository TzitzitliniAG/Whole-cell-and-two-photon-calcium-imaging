function T = f_corr_table3(plateau, APs, PPonly, nWC, cellPrefix, indicatorName)
    %F_CORR_TABLE3 Long-format correlations for APs, suprathreshold duration,
    % and smoothed AP-removed Vm (PP-only).
    %
    % T = f_corr_table3(PP8_SubD, AP8, PP8, N.nWC8_2, "G8_", "GCaMP8m");
    % T = f_corr_table3(PP6_SubD, AP6, PP6, N.nWC6, "G6_", "GCaMP6s");
    %
    % All observations must refer to the same neuron ordering. Whole-cell
    % neurons must occupy positions 1:nWC. PP-only is whole-cell ONLY.
    % Inputs may be numeric vectors or structs with the field .corr_EMA.
    % Returns one row per predictor per neuron (three for whole-cell; two
    % for cell-attached). Missing correlations remain NaN and should be
    % excluded at the COMPLETE-CELL level before paired comparisons.
    
    rPlat = f_getCorrelations(plateau, 'plateau');
    rAP   = f_getCorrelations(APs, 'APs');
    rPP   = f_getCorrelations(PPonly, 'PPonly');
    
    n = numel(rPlat);
    if numel(rAP) ~= n
        error('f_corr_table3:LengthMismatch', ...
            'plateau and APs must contain one correlation per neuron.');
    end
    if ~isscalar(nWC) || ~isfinite(nWC) || nWC < 1 || nWC > n || nWC ~= round(nWC)
        error('f_corr_table3:InvalidNWC', ...
            'nWC must be an integer from 1 to the total number of neurons.');
    end
    
    % Accept either an nWC-element PP-only vector OR an n-element vector with
    % explicit NaNs for the non-whole-cell recordings. Never fill CA with zero.
    if numel(rPP) == nWC
        % Expected layout.
    elseif numel(rPP) == n && all(isnan(rPP(nWC+1:end)))
        rPP = rPP(1:nWC);
    else
        error('f_corr_table3:PPonlyLength', ...
            ['PPonly must have nWC=%d values (whole-cell neurons only), ' ...
             'or n=%d values with NaN for every cell-attached neuron.'], nWC, n);
    end
    
    rec = [repmat("WholeCell",nWC,1); repmat("CellAttached",n-nWC,1)];
    ids = string(cellPrefix) + string((1:n)');
    
    % Three blocks: n AP correlations, n suprathreshold correlations,
    % and nWC AP-removed correlations. No PP-only rows for CA recordings.
    T = table();
    T.R = [rAP; rPlat; rPP];
    T.Z = f_fisherTransform(T.R);
    T.Signal = categorical( ...
        [repmat("APs",n,1); repmat("Plateau",n,1); repmat("PPonly",nWC,1)], ...
        {'APs','Plateau','PPonly'});
    T.CellID = categorical([ids; ids; ids(1:nWC)]);
    T.Recording = categorical([rec; rec; rec(1:nWC)], ...
        {'WholeCell','CellAttached'});
    T.Indicator = categorical(repmat(string(indicatorName),height(T),1), ...
        {'GCaMP8m','GCaMP6s'});
    
    
    %% Fisher-averaged correlations by predictor
    
    predictors = ["APs"; "Plateau"; "PPonly"];
    
    NPerPredictor = zeros(3,1);
    Mean_r = nan(3,1);
    Mean_z = nan(3,1);
    FisherMean_r = nan(3,1);
    
    for k = 1:3
        idx = string(T.Signal) == predictors(k) & ...
              isfinite(T.R) & isfinite(T.Z);
    
        NPerPredictor(k) = sum(idx);
        Mean_r(k) = mean(T.R(idx));
        Mean_z(k) = mean(T.Z(idx));
        FisherMean_r(k) = tanh(Mean_z(k));
    end
    
    summaryTable = table(predictors, NPerPredictor, Mean_r, Mean_z, FisherMean_r, ...
        'VariableNames', {'Predictor','N','Mean_r','Mean_z','FisherMean_r'});
    
    fprintf('\n=== %s: FISHER-AVERAGED CORRELATIONS ===\n', ...
        string(indicatorName));
    disp(summaryTable);

end