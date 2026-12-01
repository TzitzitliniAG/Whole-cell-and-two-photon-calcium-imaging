%% ============================================================
% CROSS-VALIDATED PREDICTION OF CONTINUOUS CALCIUM SIGNAL
%% Parallel analysis for GCaMP8m and GCaMP6s
%  paired delta-CV-R2 statistics and PP-only WC restriction
%% Models per neuron:
%   1. Signal only (suprathreshold duration or AP-removed Vm)
%   2. AP number only
%   3. Signal + AP number
%% Inclusion criterion for inferential CV analyses:
%   nPlateau >= Var.Kfold
%% Tables created:
%   CV8_all      = all GCaMP8m neurons before exclusion
%   CV6_all      = all GCaMP6s neurons before exclusion
%   CV_all       = all neurons before exclusion
%   CV_exclusion = neurons failing the Var.Kfold plateau criterion
%   CV8          = included GCaMP8m neurons
%   CV6          = included GCaMP6s neurons
%   CVall        = all included neurons used for statistics
% ============================================================
Var.Kfold  = 5;
Var.gapSec = 2;      % temporal buffer around each held-out block
% CHANGE THIS ONLY to switch predictors:
%   'SubD'   : PP8_SubD / PP6_SubD; G8 whole-cell AND cell-attached
%   'PPonly' : PP8 / PP6; whole-cell neurons ONLY
predictor.Mode = "SubD";
assert(ismember(predictor.Mode,["SubD","PPonly"]), ...
    'predictor.Mode must be SubD or PPonly.');
predictor.Tag = char(lower(predictor.Mode));
if predictor.Mode == "PPonly"
    predictor.Label = 'AP Vm (PP only)';
else
    predictor.Label = 'S duration';
end
fprintf('\nPredictor = %s; CV = %d folds, temporal gap = %.1f s\n', ...
    predictor.Label,Var.Kfold,Var.gapSec);

conditionCats = {'GCaMP8m whole-cell','GCaMP8m cell-attached','GCaMP6s'};
indicatorCats = {'GCaMP8m','GCaMP6s'};
%% ============================================================
% 1. RUN CROSS-VALIDATION: GCaMP8m
% ============================================================
% For PPonly, subset *all* predictors, calcium and time consistently.
% Do NOT mutate cell8m (the original script truncated it between runs).
if predictor.Mode == "PPonly"
    nExpected8 = N.nWC8_2;
    x8 = f_local_take_first_neurons(PP8.resamp_smooth, ...
        nExpected8,N.nAll_8,'PP8.resamp_smooth');
    a8 = f_local_take_first_neurons(AP8.resamp_smooth, ...
        nExpected8,N.nAll_8,'AP8.resamp_smooth');
    y8 = f_local_take_first_neurons(GCamp8.Cal_sig, ...
        nExpected8,N.nAll_8,'GCamp8.Cal_sig');
    t8 = f_local_take_first_neurons(GCamp8.time_transients, ...
        nExpected8,N.nAll_8,'GCamp8.time_transients');
else
    nExpected8 = N.nAll_8;
    x8 = PP8_SubD.resamp_smooth;
    a8 = AP8.resamp_smooth;
    y8 = GCamp8.Cal_sig;
    t8 = GCamp8.time_transients;
end

CV8 = f_compare_trace_CV(x8,a8,y8,t8,"G8",Var.Kfold,Var.gapSec);
n8 = height(CV8);
assert(n8 == nExpected8, ...
    'GCaMP8 returned %d cells; expected %d for %s. Check alignment.', ...
    n8,nExpected8,predictor.Tag);
assert(numel(cell8m) >= n8, ...
    'cell8m has only %d cells; CV8 has %d.',numel(cell8m),n8);
clear x8 a8 y8 t8 nExpected8
% ------------------------------------------------------------
% Event counts from the existing classification
% ------------------------------------------------------------
nBurstOnly8 = nan(n8,1);
nPlateau8   = nan(n8,1);

for i = 1:n8
    nBurstOnly8(i) = numel(cell8m{i}.burstAPs.rows);
    nPlateau8(i)   = numel(cell8m{i}.plateau.rows);
end

CV8.nBurstOnly = nBurstOnly8;
CV8.nPlateau   = nPlateau8;
CV8.nEvents    = nBurstOnly8 + nPlateau8;

CV8.fracPlateau = CV8.nPlateau ./ CV8.nEvents;
CV8.fracPlateau(CV8.nEvents == 0) = NaN;

% Signed out-of-sample predictive advantage (one difference per cell).
CV8.DeltaR2CV = CV8.R2_Plateau - CV8.R2_APs;
CV8.DeltaR2 = CV8.DeltaR2CV; % backwards-compatible alias
CV8.UniquePlateau = CV8.R2_Joint - CV8.R2_APs;
CV8.UniqueAPs     = CV8.R2_Joint - CV8.R2_Plateau;

% Calcium indicator
CV8.Indicator = categorical( ...
    repmat("GCaMP8m",n8,1),indicatorCats);

% Experimental condition based on ORIGINAL cell identity
% G8_1:G8_8  = whole-cell
% G8_9:G8_15 = cell-attached
cellNum8 = str2double(extractAfter(string(CV8.CellID),"G8_"));

condition8 = repmat("GCaMP8m cell-attached",n8,1);
condition8(cellNum8 <= N.nWC8_2) = "GCaMP8m whole-cell";

CV8.Condition = categorical(condition8,conditionCats);

% Consistent event-sampling criterion for both signal definitions.
% An additional finite-R2 requirement protects all paired tests.
CV8.IncludedCV = CV8.nPlateau >= Var.Kfold & ...
    isfinite(CV8.R2_Plateau) & isfinite(CV8.R2_APs);
CV8.CVstatus = repmat("Included",n8,1);
CV8.CVstatus(CV8.nPlateau < Var.Kfold) = "Insufficient plateau sampling";
CV8.CVstatus(CV8.nPlateau >= Var.Kfold & ~CV8.IncludedCV) = ...
    "Nonfinite predictor CV R2";
CV8.CVstatus = categorical(CV8.CVstatus, ...
    {'Included','Insufficient plateau sampling','Nonfinite predictor CV R2'});

% Preserve complete GCaMP8m table
CV8_all = CV8;
%% ============================================================
% 2. RUN CROSS-VALIDATION: GCaMP6s
% ============================================================
% All GCaMP6s neurons are whole-cell in this dataset.
if predictor.Mode == "PPonly"
    x6 = PP6.resamp_smooth;
else
    x6 = PP6_SubD.resamp_smooth;
end
CV6 = f_compare_trace_CV(x6,AP6.resamp_smooth, ...
    GCamp6.Cal_sig,GCamp6.time_transients,"G6",Var.Kfold,Var.gapSec);

n6 = height(CV6);

assert(numel(cell6s) == n6, ...
    ['cell6s contains %d cells but CV6 contains %d cells. ' ...
     'Check cell order before continuing.'], ...
     numel(cell6s),n6);
% ------------------------------------------------------------
% Event counts from the existing classification
% ------------------------------------------------------------
nBurstOnly6 = nan(n6,1);
nPlateau6   = nan(n6,1);

for i = 1:n6
    nBurstOnly6(i) = numel(cell6s{i}.burstAPs.rows);
    nPlateau6(i)   = numel(cell6s{i}.plateau.rows);
end

CV6.nBurstOnly = nBurstOnly6;
CV6.nPlateau   = nPlateau6;
CV6.nEvents    = nBurstOnly6 + nPlateau6;

CV6.fracPlateau = CV6.nPlateau ./ CV6.nEvents;
CV6.fracPlateau(CV6.nEvents == 0) = NaN;

% Plateau-vs-AP difference and incremental predictive contributions
CV6.DeltaR2CV = CV6.R2_Plateau - CV6.R2_APs;
CV6.DeltaR2 = CV6.DeltaR2CV; % backwards-compatible alias
CV6.UniquePlateau = CV6.R2_Joint - CV6.R2_APs;
CV6.UniqueAPs     = CV6.R2_Joint - CV6.R2_Plateau;

% Calcium indicator
CV6.Indicator = categorical( ...
    repmat("GCaMP6s",n6,1),indicatorCats);

% All GCaMP6s recordings share the same plotting condition
CV6.Condition = categorical( ...
    repmat("GCaMP6s",n6,1),conditionCats);

% Same inclusion rule as GCaMP8m.
CV6.IncludedCV = CV6.nPlateau >= Var.Kfold & ...
    isfinite(CV6.R2_Plateau) & isfinite(CV6.R2_APs);
CV6.CVstatus = repmat("Included",n6,1);
CV6.CVstatus(CV6.nPlateau < Var.Kfold) = "Insufficient plateau sampling";
CV6.CVstatus(CV6.nPlateau >= Var.Kfold & ~CV6.IncludedCV) = ...
    "Nonfinite predictor CV R2";
CV6.CVstatus = categorical(CV6.CVstatus, ...
    {'Included','Insufficient plateau sampling','Nonfinite predictor CV R2'});

% Preserve complete GCaMP6s table
CV6_all = CV6;
%% ============================================================
% 3. CREATE POOLED TABLES
% ============================================================
% Select variables that are common to both groups.
% Fold-level diagnostic variables are retained as well.
commonVars = {'CellID', ...
    'R2_Plateau','R2_APs','R2_Joint', ...
    'RMSE_Plateau','RMSE_APs','RMSE_Joint', ...
    'DeltaR2_Plateau_given_APs', ...
    'DeltaR2_APs_given_Plateau', ...
    'r_Plateau_APs','VIF', ...
    'FoldR2_Plateau','FoldR2_APs','FoldR2_Joint', ...
    'FoldVIF','FoldNullSSE','FoldCalciumSD', ...
    'FoldPlateauTrainSD','FoldPlateauTestSD', ...
    'FoldAPTrainSD','FoldAPTestSD', ...
    'FoldBeta_Plateau','FoldBeta_APs', ...
    'nBurstOnly','nPlateau','nEvents','fracPlateau', ...
    'DeltaR2','DeltaR2CV','UniquePlateau','UniqueAPs', ...
    'Indicator','Condition','IncludedCV','CVstatus'};

% All neurons before exclusion
CV_all = [CV8_all(:,commonVars); CV6_all(:,commonVars)];

% Neurons that fail the Var.Kfold plateau-sampling criterion
CV_exclusion = CV_all(~CV_all.IncludedCV,:);

% Included neurons separately by indicator
CV8 = CV8_all(CV8_all.IncludedCV,:);
CV6 = CV6_all(CV6_all.IncludedCV,:);

% Included neurons pooled for the primary inferential analyses
CVall = CV_all(CV_all.IncludedCV,:);

% CellID as categorical for mixed-effects grouping
CVall.CellID = categorical(CVall.CellID);

% PRIMARY inference: within-neuron DeltaCVR2, then group comparisons.
[DeltaStats,DeltaBetween] = f_deltaR2CV_statistics(CVall,conditionCats);

% Export complete per-neuron differences and inferential results.
writetable(CVall(:,{'CellID','Indicator','Condition','nPlateau', ...
    'R2_Plateau','R2_APs','R2_Joint','DeltaR2CV', ...
    'UniquePlateau','UniqueAPs'}), ...
    sprintf('CV_neurons_%s.csv',predictor.Tag));
writetable(DeltaStats,sprintf('CV_delta_stats_%s.csv',predictor.Tag));
writetable(DeltaBetween,sprintf('CV_delta_groups_%s.csv',predictor.Tag));
%{
save(sprintf('CV_data_%s.mat',predictor.Tag), ...
    'CV_all','CVall','CV_exclusion','DeltaStats','DeltaBetween', ...
    'predictor.Mode','Var.Kfold','Var.gapSec');
%}
%% ============================================================
% 4. REPORT INCLUSION / EXCLUSION
% ============================================================
fprintf('\n============================================\n')
fprintf('CROSS-VALIDATION SAMPLING CRITERION\n')
fprintf('Required classified plateau events: nPlateau >= Var.Kfold = %d\n',Var.Kfold)
fprintf('Finite single-predictor CV R2 is also required.\n')
fprintf('============================================\n')

fprintf('GCaMP8m: %d total, %d included, %d excluded\n', ...
    height(CV8_all),sum(CV8_all.IncludedCV),sum(~CV8_all.IncludedCV))

fprintf('GCaMP6s: %d total, %d included, %d excluded\n', ...
    height(CV6_all),sum(CV6_all.IncludedCV),sum(~CV6_all.IncludedCV))

fprintf('All cells: %d total, %d included, %d excluded\n', ...
    height(CV_all),sum(CV_all.IncludedCV),sum(~CV_all.IncludedCV))

fprintf('\nExcluded cells:\n')
disp(CV_exclusion(:,{ ...
    'CellID','Condition','nBurstOnly','nPlateau','nEvents', ...
    'R2_Plateau','R2_APs','R2_Joint','DeltaR2'}))

fprintf('============================================\n')
%% ============================================================
% 5. SECONDARY MIXED MODEL: ONE SIGNAL vs AP-only CV R2
%    Only whole-cell neurons for indicator comparisons.
%    Primary inference is the neuron-level paired DeltaStats above.
% ============================================================
n = height(CVall);

T_R2 = table;
T_R2.CVR2 = [CVall.R2_APs; CVall.R2_Plateau];

T_R2.Predictor = categorical([repmat("APs",n,1); ...
    repmat("Plateau",n,1)], {'APs','Plateau'});

T_R2.CellID = [CVall.CellID; CVall.CellID];
T_R2.Indicator = [CVall.Indicator; CVall.Indicator];
T_R2.Condition = [CVall.Condition; CVall.Condition];

% Avoid mixing G8 cell-attached with G8 whole-cell in indicator tests.
T_R2_WC = T_R2(T_R2.Condition ~= 'GCaMP8m cell-attached',:);

% Common effect, retaining calcium indicator as covariate
lme_CVR2 = fitlme(T_R2_WC, ...
    'CVR2 ~ Predictor + Indicator + (1|CellID)', ...
    'FitMethod','REML');

disp(lme_CVR2)
disp(lme_CVR2.Coefficients)

% Does Plateau-vs-AP advantage differ by calcium indicator?
lme_CVR2_interaction = fitlme(T_R2_WC, ...
    'CVR2 ~ Predictor*Indicator + (1|CellID)', ...
    'FitMethod','REML');

disp(lme_CVR2_interaction.Coefficients)

% Formal interaction comparison with ML
lme_CVR2_noInt_ML = fitlme(T_R2_WC, ...
    'CVR2 ~ Predictor + Indicator + (1|CellID)', ...
    'FitMethod','ML');

lme_CVR2_Int_ML = fitlme(T_R2_WC, ...
    'CVR2 ~ Predictor*Indicator + (1|CellID)', ...
    'FitMethod','ML');

comparison_CVR2 = compare(lme_CVR2_noInt_ML,lme_CVR2_Int_ML);
disp(comparison_CVR2)
%% ============================================================
% 6. UNIQUE CROSS-VALIDATED PREDICTIVE CONTRIBUTION
% ============================================================
fprintf('\n============================================\n')
fprintf('EXPLORATORY POOLED INCREMENTAL PREDICTION\n')
fprintf('============================================\n')

fprintf('Mean Plateau | APs = %.3f\n',mean(CVall.UniquePlateau,'omitnan'))
fprintf('Median Plateau | APs = %.3f\n',median(CVall.UniquePlateau,'omitnan'))
fprintf('Mean APs | Plateau = %.3f\n',mean(CVall.UniqueAPs,'omitnan'))
fprintf('Median APs | Plateau = %.3f\n',median(CVall.UniqueAPs,'omitnan'))
fprintf('============================================\n')

% ------------------------------------------------------------
% Does Plateau add predictive information beyond AP count?
% ------------------------------------------------------------
xPlateau = CVall.UniquePlateau;
xPlateau = xPlateau(isfinite(xPlateau));

[hPlateau,pPlateau,CIPlateau,statsPlateau] = ttest(xPlateau,0);

fprintf('\n============================================\n')
fprintf('PLATEAU UNIQUE CONTRIBUTION BEYOND APs\n')
fprintf('============================================\n')
fprintf('n = %d cells\n',numel(xPlateau))
fprintf('Mean Delta CV R2 = %.3f\n',mean(xPlateau))
fprintf('95%% CI = %.3f to %.3f\n',CIPlateau(1),CIPlateau(2))
fprintf('t(%d) = %.3f\n',statsPlateau.df,statsPlateau.tstat)
fprintf('p = %.4g\n',pPlateau)
fprintf('============================================\n')

% ------------------------------------------------------------
% Do APs add predictive information beyond Plateau?
% ------------------------------------------------------------
xAP = CVall.UniqueAPs;
xAP = xAP(isfinite(xAP));

[hAP,pAP,CIAP,statsAP] = ttest(xAP,0);

fprintf('\n============================================\n')
fprintf('AP UNIQUE CONTRIBUTION BEYOND PLATEAU\n')
fprintf('============================================\n')
fprintf('n = %d cells\n',numel(xAP))
fprintf('Mean Delta CV R2 = %.3f\n',mean(xAP))
fprintf('95%% CI = %.3f to %.3f\n',CIAP(1),CIAP(2))
fprintf('t(%d) = %.3f\n',statsAP.df,statsAP.tstat)
fprintf('p = %.4g\n',pAP)
fprintf('============================================\n')

% Nonparametric sensitivity tests
pPlateau_SR = signrank(CVall.UniquePlateau,0);
pAP_SR      = signrank(CVall.UniqueAPs,0);

fprintf('\nWilcoxon signed-rank sensitivity:\n')
fprintf('Plateau | APs: p = %.3g\n',pPlateau_SR)
fprintf('APs | Plateau: p = %.3g\n',pAP_SR)

%% ============================================================
% 7. DESCRIPTIVE CV SUMMARY
% ============================================================
fprintf('\n============================================\n')
fprintf('CROSS-VALIDATED TRACE PREDICTION\n')
fprintf('============================================\n')
fprintf('Mean CV R2 Plateau = %.3f\n',mean(CVall.R2_Plateau,'omitnan'))
fprintf('Mean CV R2 APs     = %.3f\n',mean(CVall.R2_APs,'omitnan'))
fprintf('Mean CV R2 Joint   = %.3f\n',mean(CVall.R2_Joint,'omitnan'))
fprintf('Median CV R2 Plateau = %.3f\n',median(CVall.R2_Plateau,'omitnan'))
fprintf('Median CV R2 APs     = %.3f\n',median(CVall.R2_APs,'omitnan'))
fprintf('Median CV R2 Joint   = %.3f\n',median(CVall.R2_Joint,'omitnan'))
fprintf('Median Plateau-AP predictor correlation = %.3f\n', ...
    median(CVall.r_Plateau_APs,'omitnan'))
fprintf('Median VIF = %.2f\n',median(CVall.VIF,'omitnan'))
fprintf('============================================\n')

%% ============================================================
% 8. PLOT: AP-only vs Plateau-only CV R2
%    ALL cells shown; excluded cells are open symbols
%    Condition labels preserved:
%      GCaMP8m whole-cell
%      GCaMP8m cell-attached
%      GCaMP6s
% ============================================================
figure; hold on

C = lines(3);
markers = {'o','o','^'};
condNames = categories(CV_all.Condition);
activeGroups = find(arrayfun(@(j) any(CV_all.Condition == condNames{j}), ...
    1:numel(condNames)));
activeGroupLabels = condNames(activeGroups(:));
hCond = gobjects(numel(activeGroups),1);

for ii = 1:numel(activeGroups)
    g = activeGroups(ii)
    idxGroup = CV_all.Condition == condNames{g};
    idxIncluded = idxGroup & CV_all.IncludedCV;
    idxExcluded = idxGroup & ~CV_all.IncludedCV;

    % Included = filled symbols
    scatter(CV_all.R2_APs(idxIncluded), ...
            CV_all.R2_Plateau(idxIncluded), ...
            65,C(g,:),markers{g},'filled', ...
            'MarkerFaceAlpha',0.7, ...
            'HandleVisibility','off');

    % Excluded = open symbols
    scatter(CV_all.R2_APs(idxExcluded), ...
            CV_all.R2_Plateau(idxExcluded), ...
            85,C(g,:),markers{g}, ...
            'LineWidth',1.6, ...
            'HandleVisibility','off');

    % Dummy legend handle for condition
    hCond(ii) = scatter(nan,nan,65,C(g,:),markers{g},'filled');
end

% Identity line
lims = [ ...
    min([CV_all.R2_APs;CV_all.R2_Plateau],[],'omitnan'), ...
    max([CV_all.R2_APs;CV_all.R2_Plateau],[],'omitnan')];

plot(lims,lims,'k--','HandleVisibility','off')

% Open symbol explaining exclusion
hExcluded = scatter(nan,nan,85,'k','o','LineWidth',1.6);

xlabel('AP predictor CV R^2')
ylabel(sprintf('%s predictor CV R^2',predictor.Label))

legend([hCond;hExcluded], ...
    [activeGroupLabels; {'Insufficient CV sampling / invalid R^2'}], ...
    'Location','best','Box','off')
% Equal numerical axes ensure identity line is truly at 45 degrees.
xlim(lims); ylim(lims);
axis square
box off
 set(gcf,'pos',[1000 500 200 200]) %(X,Y,L,H)
%saveas(gcf,sprintf('predictor_CV_%s.svg',predictor.Tag))
xlim([-0.6 1])
ylim([-0.6 1])

%% ============================================================
% 8B. PLOT: Delta CV R2 per neuron, by experimental condition
%      Filled points = individual included neurons
%      Black point / error bar = mean and 95% paired t CI
% ============================================================
figure; hold on
nGroups = height(DeltaStats);
for k = 1:nGroups
    g = find(strcmp(condNames,char(DeltaStats.Group(k))),1);
    idx = string(CVall.Condition) == DeltaStats.Group(k);
    d = CVall.DeltaR2CV(idx);
    d = d(isfinite(d));
    % Evenly spaced small horizontal offsets; no random jitter.
    jitter = linspace(-0.12,0.12,numel(d))';
    scatter(k + jitter,d,48,C(g,:),markers{g},'filled', ...
        'MarkerFaceAlpha',0.75,'HandleVisibility','off');
    if isfinite(DeltaStats.CI_Lower(k)) && isfinite(DeltaStats.CI_Upper(k))
        errorbar(k,DeltaStats.MeanDelta(k), ...
            DeltaStats.MeanDelta(k)-DeltaStats.CI_Lower(k), ...
            DeltaStats.CI_Upper(k)-DeltaStats.MeanDelta(k), ...
            'k','LineWidth',1.5,'CapSize',9,'HandleVisibility','off');
    end
    plot(k,DeltaStats.MeanDelta(k),'kd', ...
        'MarkerFaceColor','k','MarkerSize',6,'HandleVisibility','off');
end
yline(0,'k--','HandleVisibility','off');
xlim([0.5 nGroups+0.5]);
xticks(1:nGroups);
xticklabels(cellstr(DeltaStats.Group));
xtickangle(18);
ylabel(sprintf('Delta CV R^2 (%s minus APs)',predictor.Label));
title('Neuron-level predictive advantage');
box off
set(gcf,'Position',[750 350 570 420]);
ylim([-0.2 0.5])
%saveas(gcf,sprintf('delta_CV_R2_%s.svg',predictor.Tag));

%% ============================================================
% 9. PLOT: UNIQUE PREDICTIVE CONTRIBUTIONS
%    Included cells only; three conditions retained
% ============================================================
figure; hold on
n = height(CVall);
% Small deterministic horizontal offsets by condition
conditionOffset = zeros(n,1);

conditionOffset(CVall.Condition == 'GCaMP8m whole-cell')     = -0.1;
conditionOffset(CVall.Condition == 'GCaMP8m cell-attached') =  0.00;
conditionOffset(CVall.Condition == 'GCaMP6s')               =  0.1;
% ============================================================
% Plot each condition
% Paired lines and points use the SAME color
% ============================================================
for ii = 1:numel(activeGroups)
    g = activeGroups(ii);
    idx = CVall.Condition == condNames{g};
    cellIdx = find(idx);
    % ---------------------------------------------------------
    % Paired lines
    % ---------------------------------------------------------
    for j = 1:numel(cellIdx)
        i = cellIdx(j);
        plot( ...
            [1 2] + conditionOffset(i), ...
            [CVall.UniquePlateau(i), ...
             CVall.UniqueAPs(i)], ...
            '-','Color',C(g,:), ...
            'LineWidth',1, ...
            'HandleVisibility','off');
    end
    % ---------------------------------------------------------
    % Individual points
    % ---------------------------------------------------------
    scatter(1 + conditionOffset(idx), ...
        CVall.UniquePlateau(idx), ...
        60,C(g,:), markers{g},'filled', ...
        'HandleVisibility','off');
    scatter( ...
        2 + conditionOffset(idx), ...
        CVall.UniqueAPs(idx), ...
        60,C(g,:),markers{g},'filled', ...
        'HandleVisibility','off');
end

% Means across all included neurons
m1 = mean(CVall.UniquePlateau,'omitnan');
m2 = mean(CVall.UniqueAPs,'omitnan');

plot([0.78 1.22],[m1 m1],'k-','LineWidth',2)
plot([1.78 2.22],[m2 m2],'k-','LineWidth',2)

yline(0,'k--')
xlim([0.5 2.5])
xticks([1 2])
%xticklabels({sprintf('%s | APs',predictor.Label), ...
%    sprintf('APs | %s',predictor.Label)})
xtickangle(12)
ylabel('Incremental cross-validated R^2')
box off
% Legend for conditions
h = gobjects(numel(activeGroups),1);
for ii = 1:numel(activeGroups)
    g = activeGroups(ii);
    h(ii) = scatter(nan,nan,60,C(g,:),markers{g},'filled');
end
legend(h, activeGroupLabels, 'Location','best','Box','off')
set(gcf,'pos',[800 450 200 300]) %(X,Y,L,H)
%saveas(gcf,sprintf('contribution_%s.svg',predictor.Tag))

ylim([-0.1 0.5])
%% ============================================================
% 10. OPTIONAL: inspect the exclusion table directly
% ============================================================
disp(CV_exclusion(:,{ ...
    'CellID','Condition','nBurstOnly','nPlateau','nEvents', ...
    'R2_Plateau','R2_APs','R2_Joint','DeltaR2', ...
    'UniquePlateau','UniqueAPs'}))


