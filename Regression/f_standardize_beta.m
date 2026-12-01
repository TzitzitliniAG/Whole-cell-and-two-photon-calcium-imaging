% UNIQUE CONTRIBUTION OF HALF-WIDTH AND AP NUMBER
% ============================================================
function ContributionTable = f_standardize_beta (FIT)
nCells = numel(FIT);
Neuron        = (1:nCells)';
N             = nan(nCells,1);
r_HW_AP       = nan(nCells,1);
VIF           = nan(nCells,1);
beta_HW       = nan(nCells,1);
beta_AP       = nan(nCells,1);
p_HW          = nan(nCells,1);
p_AP          = nan(nCells,1);

partialR2_HW  = nan(nCells,1);
partialR2_AP  = nan(nCells,1);

R2_full       = nan(nCells,1);

for i = 1:nCells

    hw = FIT{i}.x_halfwidth(:);
    ap = FIT{i}.x_APs(:);
    y  = FIT{i}.y(:);

    % Important: all 3 variables must correspond event-by-event
    if ~(length(hw)==length(ap) && length(ap)==length(y))
        error('Neuron %d: vectors do not have equal lengths.',i)
    end

    good = isfinite(hw) & isfinite(ap) & isfinite(y);

    hw = hw(good);
    ap = ap(good);
    y  = y(good);

    N(i) = length(y);

    % Relationship between predictors
    r_HW_AP(i) = corr(hw,ap,'Type','Pearson');

    % With two predictors:
    VIF(i) = 1/(1-r_HW_AP(i)^2);

    % Standardize variables
    % Allows direct comparison of effect sizes
    hwZ = zscore(hw);
    apZ = zscore(ap);
    yZ  = zscore(y);

    Tcell = table(yZ,hwZ,apZ,...
        'VariableNames',{'Y','Halfwidth','APs'});

    % Full model
    mdl_full = fitlm(Tcell,...
        'Y ~ Halfwidth + APs');

    beta_HW(i) = mdl_full.Coefficients.Estimate(2);
    beta_AP(i) = mdl_full.Coefficients.Estimate(3);

    p_HW(i) = mdl_full.Coefficients.pValue(2);
    p_AP(i) = mdl_full.Coefficients.pValue(3);

    R2_full(i) = mdl_full.Rsquared.Ordinary;

    % Reduced models

    % Remove half-width
    mdl_noHW = fitlm(Tcell,...
        'Y ~ APs');

    % Remove AP number
    mdl_noAP = fitlm(Tcell,...
        'Y ~ Halfwidth');

    % Partial R2

    SSE_full = mdl_full.SSE;

    SSE_noHW = mdl_noHW.SSE;
    SSE_noAP = mdl_noAP.SSE;

    partialR2_HW(i) = ...
        (SSE_noHW - SSE_full) / SSE_noHW;

    partialR2_AP(i) = ...
        (SSE_noAP - SSE_full) / SSE_noAP;

end

ContributionTable = table(...
    Neuron,N,...
    r_HW_AP,VIF,...
    beta_HW,p_HW,...
    beta_AP,p_AP,...
    partialR2_HW,partialR2_AP,...
    R2_full);
end