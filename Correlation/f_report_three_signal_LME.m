function OUT = f_report_three_signal_LME(T)
%F_REPORT_THREE_SIGNAL_LME Compare 3 predictors in whole-cell recordings.
% Input: one correlation per cell per signal, for both indicators.
% Required columns: Z, R, Signal, CellID, Indicator, Recording.
% Signal must have APs, Plateau (suprathreshold duration), PPonly
% (smoothed Vm after AP removal). Only whole-cell data are allowed.
%
% REML model: Z ~ Signal*Indicator + (1|CellID)
% ML LRT: interaction versus additive model
% Returns nine planned contrasts:
%  3 pairwise comparisons within GCaMP8m
%  3 pairwise comparisons within GCaMP6s
%  3 between-indicator differences in these pairwise effects
% Two-sided p-values and CIs use coefTest default residual DF method.
% Holm-adjusted p-values are provided within each 3-test family.

required = {'Z','R','Signal','CellID','Indicator','Recording'};
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Input T must contain Z, R, Signal, CellID, Indicator, Recording.');
assert(all(string(T.Recording)=="WholeCell"), ...
    'The three-signal model must include whole-cell neurons only.');
assert(all(isfinite(T.Z)), ...
    'Remove incomplete neurons before running three-signal LME.');

T.Signal = categorical(string(T.Signal),{'APs','Plateau','PPonly'});
T.Indicator = categorical(string(T.Indicator),{'GCaMP8m','GCaMP6s'});
T.CellID = categorical(string(T.CellID));
assert(~any(isundefined(T.Signal)) && ~any(isundefined(T.Indicator)), ...
    'Unexpected signal or indicator category.');

% Verify exactly three valid rows per neuron, each with a distinct signal.
[uniqueCells,~,groupIndex] = unique(string(T.CellID));
nPerCell = accumarray(groupIndex,1);
assert(all(nPerCell==3), ...
    'Each included whole-cell neuron must have exactly 3 signal rows.');
for k = 1:numel(uniqueCells)
    assert(numel(unique(T.Signal(groupIndex==k)))==3, ...
        'Each included neuron must have APs, Plateau, and PPonly.');
end
assert(any(T.Indicator=='GCaMP8m') && any(T.Indicator=='GCaMP6s'), ...
    'Both GCaMP8m and GCaMP6s cells are required for the interaction.');

OUT.nGCaMP8m = numel(unique(T.CellID(T.Indicator=='GCaMP8m')));
OUT.nGCaMP6s = numel(unique(T.CellID(T.Indicator=='GCaMP6s')));
OUT.nCells = OUT.nGCaMP8m + OUT.nGCaMP6s;

% Baseline = AP correlation in GCaMP8m. Cell is a random intercept.
OUT.lme_REML = fitlme(T, ...
    'Z ~ Signal*Indicator + (1|CellID)', 'FitMethod','REML');
OUT.lme_additive_ML = fitlme(T, ...
    'Z ~ Signal + Indicator + (1|CellID)', 'FitMethod','ML');
OUT.lme_interaction_ML = fitlme(T, ...
    'Z ~ Signal*Indicator + (1|CellID)', 'FitMethod','ML');
OUT.interaction_LRT = compare(OUT.lme_additive_ML, ...
                              OUT.lme_interaction_ML);

coef = OUT.lme_REML.Coefficients;
coefNames = string(coef.Name);
p = numel(coefNames);

% Construct basis vectors using names (not fragile coefficient indices).
idxPlat = find(coefNames=="Signal_Plateau");
idxPP = find(coefNames=="Signal_PPonly");
idxPlatInt = find(contains(coefNames,'Signal_Plateau') & ...
                  contains(coefNames,'Indicator_GCaMP6s'));
idxPPInt = find(contains(coefNames,'Signal_PPonly') & ...
                contains(coefNames,'Indicator_GCaMP6s'));
assert(all([numel(idxPlat),numel(idxPP), ...
            numel(idxPlatInt),numel(idxPPInt)]==1), ...
    'Could not identify model terms. Inspect OUT.lme_REML.Coefficients.');

ePlat = zeros(1,p); ePlat(idxPlat)=1;
ePP = zeros(1,p); ePP(idxPP)=1;
iPlat = zeros(1,p); iPlat(idxPlatInt)=1;
iPP = zeros(1,p); iPP(idxPPInt)=1;

% Joint 2-df Wald test on both Signal x Indicator coefficients.
[OUT.interaction_Wald_p, OUT.interaction_Wald_F, ...
 OUT.interaction_Wald_df1, OUT.interaction_Wald_df2] = ...
    coefTest(OUT.lme_REML,[iPlat;iPP]);

% Contrast = first named signal minus second named signal.
% Between-indicator contrasts = GCaMP6s effect minus GCaMP8m effect.
C = [ePlat; ...                     % G8 Plateau - APs
     ePP; ...                       % G8 PPonly - APs
     ePP-ePlat; ...                 % G8 PPonly - Plateau
     ePlat+iPlat; ...               % G6 Plateau - APs
     ePP+iPP; ...                   % G6 PPonly - APs
     (ePP-ePlat)+(iPP-iPlat); ...   % G6 PPonly - Plateau
     iPlat; ...                     % Indicator interaction for Plateau - APs
     iPP; ...                       % Indicator interaction for PPonly - APs
     iPP-iPlat];                   % Indicator interaction for PPonly - Plateau

family = [repmat("GCaMP8m",3,1); ...
          repmat("GCaMP6s",3,1); ...
          repmat("Indicator difference (G6 - G8)",3,1)];
comparison = repmat(["Plateau - APs"; ...
                     "PPonly - APs"; ...
                     "PPonly - Plateau"],3,1);

beta = coef.Estimate(:);
V = OUT.lme_REML.CoefficientCovariance;
DeltaZ = zeros(9,1); SE = zeros(9,1); Lower95 = zeros(9,1);
Upper95 = zeros(9,1); P = zeros(9,1);
for k = 1:9
    contrast = C(k,:);
    DeltaZ(k) = contrast*beta;
    SE(k) = sqrt(max(0,contrast*V*contrast'));
    [P(k),~,~,df2] = coefTest(OUT.lme_REML,contrast);
    crit = tinv(0.975,df2);
    Lower95(k) = DeltaZ(k)-crit*SE(k);
    Upper95(k) = DeltaZ(k)+crit*SE(k);
end

P_Holm = zeros(9,1);
for startIdx = [1,4,7]
    idx = startIdx:(startIdx+2);
    P_Holm(idx) = holmAdjust(P(idx));
end

OUT.contrasts = table(family,comparison,DeltaZ,SE,Lower95,Upper95,P,P_Holm, ...
    'VariableNames',{'Family','Comparison','DeltaFisherZ','SE', ...
                     'CI_Lower','CI_Upper','p','p_Holm'});

fprintf('\n===========================================================\n');
fprintf('THREE-SIGNAL WHOLE-CELL COMPARISON\n');
fprintf('GCaMP8m WC neurons: %d | GCaMP6s WC neurons: %d\n', ...
        OUT.nGCaMP8m,OUT.nGCaMP6s);
fprintf('Reference signal: APs | Reference indicator: GCaMP8m\n');
fprintf('Effects are paired differences in Fisher-z(r), not delta-r.\n');
fprintf('===========================================================\n');
disp(OUT.contrasts)
fprintf('\nSignal x Indicator interaction (joint REML Wald test):\n');
fprintf('F(%g, %g) = %.3f, p = %.4g\n', ...
    OUT.interaction_Wald_df1,OUT.interaction_Wald_df2, ...
    OUT.interaction_Wald_F,OUT.interaction_Wald_p);
fprintf('\nSecondary: ML likelihood-ratio comparison of fixed effects:\n');
disp(OUT.interaction_LRT)
end

function adj = holmAdjust(p)
% Holm adjustment for one family of p-values.
p = p(:);
m = numel(p);
[sorted,order] = sort(p);
adjustedSorted = min(1,cummax((m:-1:1)'.*sorted));
adj = zeros(m,1);
adj(order) = adjustedSorted;
end
