function OUT = f_report_signal_group_LME(T,groupVar,groupOrder,label)
%% ============================================================
% Compare Plateau-vs-AP correlation between two groups
%
% Required variables in T:
%   Z       = Fisher-z transformed Pearson correlation
%   Signal  = categorical: APs / Plateau
%   CellID  = unique cell identifier
%   groupVar = e.g. 'Recording' or 'Indicator'
%
% Example:
% OUT = f_report_signal_group_LME( ...
%     T8,'Recording',{'WholeCell','CellAttached'}, ...
%     'GCaMP8m: Whole-cell vs Cell-attached');
%
% OUT = f_report_signal_group_LME( ...
%     T_all,'Indicator',{'GCaMP8m','GCaMP6s'}, ...
%     'GCaMP8m vs GCaMP6s');
% ============================================================

%% Make sure reference categories are correct

T.Signal = reordercats(T.Signal,{'APs','Plateau'});

T.(groupVar) = reordercats( ...
    T.(groupVar),groupOrder);

group1 = string(groupOrder{1});
group2 = string(groupOrder{2});


%% ============================================================
% REML model: Group 1 as reference
% ============================================================

formula_full = sprintf( ...
    'Z ~ Signal*%s + (1|CellID)',groupVar);

OUT.lme_REML = fitlme(T, ...
    formula_full, ...
    'FitMethod','REML');

coef = OUT.lme_REML.Coefficients;
names = string(coef.Name);

% Plateau - APs effect for Group 1
iSignal = find(names == "Signal_Plateau");

OUT.group1.effect = coef.Estimate(iSignal);
OUT.group1.CI = ...
    [coef.Lower(iSignal) coef.Upper(iSignal)];
OUT.group1.p = coef.pValue(iSignal);


%% ============================================================
% Interaction: Group 2 - Group 1
% ============================================================

iInteraction = find( ...
    contains(names,"Signal_Plateau") & ...
    contains(names,groupVar));

OUT.difference = coef.Estimate(iInteraction);
OUT.difference_CI = ...
    [coef.Lower(iInteraction) coef.Upper(iInteraction)];
OUT.interaction_p = coef.pValue(iInteraction);


%% ============================================================
% Re-reference model to obtain Group 2 effect directly
% ============================================================

T2 = T;

T2.(groupVar) = reordercats( ...
    T2.(groupVar), ...
    {char(group2),char(group1)});

OUT.lme_REML_group2ref = fitlme(T2, ...
    formula_full, ...
    'FitMethod','REML');

coef2 = OUT.lme_REML_group2ref.Coefficients;
names2 = string(coef2.Name);

iSignal2 = find(names2 == "Signal_Plateau");

OUT.group2.effect = coef2.Estimate(iSignal2);
OUT.group2.CI = ...
    [coef2.Lower(iSignal2) coef2.Upper(iSignal2)];
OUT.group2.p = coef2.pValue(iSignal2);


%% ============================================================
% ML likelihood-ratio test of interaction
% ============================================================

formula_reduced = sprintf( ...
    'Z ~ Signal + %s + (1|CellID)',groupVar);

OUT.lme_noInteraction_ML = fitlme(T, ...
    formula_reduced, ...
    'FitMethod','ML');

OUT.lme_interaction_ML = fitlme(T, ...
    formula_full, ...
    'FitMethod','ML');

OUT.comparison = compare( ...
    OUT.lme_noInteraction_ML, ...
    OUT.lme_interaction_ML);


%% ============================================================
% Additional information
% ============================================================

OUT.group1.name = group1;
OUT.group2.name = group2;

OUT.nCells = numel(unique(T.CellID));

OUT.nGroup1 = numel(unique( ...
    T.CellID(T.(groupVar) == group1)));

OUT.nGroup2 = numel(unique( ...
    T.CellID(T.(groupVar) == group2)));


%% ============================================================
% Descriptive Pearson correlations by group and signal
% Each row in T represents one neuron and one signal.
% T.Z = atanh(Pearson r), so r = tanh(T.Z).
% These summaries are descriptive; the LME tests above remain on Z.
% ============================================================

groups = string(groupOrder(:));
signals = ["APs"; "Plateau"];
nRows = numel(groups) * numel(signals);

Group = strings(nRows,1);
Signal = strings(nRows,1);
N = zeros(nRows,1);
Mean_r = nan(nRows,1);
SD_r = nan(nRows,1);
Median_r = nan(nRows,1);
FisherMean_r = nan(nRows,1);

k = 0;
for g = 1:numel(groups)
    for j = 1:numel(signals)
        k = k + 1;
        Group(k) = groups(g);
        Signal(k) = signals(j);

        inGroup = string(T.(groupVar)) == groups(g);
        inSignal = string(T.Signal) == signals(j);
        z = double(T.Z(inGroup & inSignal));
        z = z(isfinite(z));
        r = tanh(z); % Original Pearson r for each neuron

        N(k) = numel(r);
        if ~isempty(r)
            Mean_r(k) = mean(r);
            SD_r(k) = std(r); % Across-neuron SD (NaN for N=1)
            Median_r(k) = median(r);
            FisherMean_r(k) = tanh(mean(z));
        end
    end
end

OUT.correlationSummary = table(Group,Signal,N,Mean_r,SD_r, ...
    Median_r,FisherMean_r);

%% ============================================================
% PRINT REPORT
% ============================================================

fprintf('\n============================================\n')
fprintf('%s\n',label)
fprintf('============================================\n')

fprintf('Total cells: n = %d\n',OUT.nCells)
fprintf('%s: n = %d\n',group1,OUT.nGroup1)
fprintf('%s: n = %d\n',group2,OUT.nGroup2)

fprintf('\n%s Plateau - APs:\n',group1)
fprintf('Delta z = %.3f\n',OUT.group1.effect)
fprintf('95%% CI = %.3f to %.3f\n', ...
    OUT.group1.CI(1),OUT.group1.CI(2))
fprintf('p = %.3g\n',OUT.group1.p)

fprintf('\n%s Plateau - APs:\n',group2)
fprintf('Delta z = %.3f\n',OUT.group2.effect)
fprintf('95%% CI = %.3f to %.3f\n', ...
    OUT.group2.CI(1),OUT.group2.CI(2))
fprintf('p = %.3g\n',OUT.group2.p)

fprintf('\nDifference in Plateau-AP effect:\n')
fprintf('%s - %s = %.3f\n', ...
    group2,group1,OUT.difference)
fprintf('95%% CI = %.3f to %.3f\n', ...
    OUT.difference_CI(1), ...
    OUT.difference_CI(2))
fprintf('Interaction p = %.3g\n', ...
    OUT.interaction_p)

fprintf('\nPearson correlation by group and predictor (one value per neuron):\n')
fprintf('Mean_r and SD_r summarize individual Pearson r values;\n')
fprintf('FisherMean_r = tanh(mean(Fisher-z)) for reference.\n')
disp(OUT.correlationSummary)

fprintf('\nLikelihood-ratio interaction test:\n')
disp(OUT.comparison)

fprintf('============================================\n')

end