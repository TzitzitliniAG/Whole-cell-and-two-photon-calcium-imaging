function [Within, Between] = f_deltaR2CV_statistics(CVall, conditionOrder)
% f_deltaR2CV_statistics
% Tests cell-level paired predictive advantage of one signal over AP count.
% Each independent observation is ONE neuron, not a fold or time sample.
%
% INPUTS
%   CVall: table with Condition, R2_Plateau, R2_APs, DeltaR2CV
%   conditionOrder: cellstr labels in desired order
%
% OUTPUTS
%   Within: paired differences from 0 within each experimental condition
%           one-sample paired-difference t test + 95% t CI;
%           signrank sensitivity; Holm correction over the groups tested.
%   Between: independent-group differences in paired DeltaR2CV:
%           G8 whole-cell vs G6 whole-cell (indicator comparison)
%           G8 whole-cell vs G8 cell-attached (recording comparison, if present)
%           Welch unequal-variance t test + 95% CI;
%           rank-sum sensitivity; exact-label-permutation p for mean difference
%           when the number of possible allocations is <=100,000.
%
% NOTE: DeltaR2CV is an OUT-OF-SAMPLE difference, not in-sample unique R2.

if ~ismember('DeltaR2CV', CVall.Properties.VariableNames)
    error('CVall must contain DeltaR2CV = R2_Plateau - R2_APs.');
end

Group = strings(0,1); N = zeros(0,1);
MeanDelta = zeros(0,1); MedianDelta = zeros(0,1); SDDelta = zeros(0,1);
CI_Lower = zeros(0,1); CI_Upper = zeros(0,1);
P_ttest = zeros(0,1); P_signrank = zeros(0,1);
N_above = zeros(0,1); N_below = zeros(0,1); N_equal = zeros(0,1);

for k = 1:numel(conditionOrder)
    label = string(conditionOrder{k});
    x = CVall.DeltaR2CV(string(CVall.Condition) == label);
    x = x(isfinite(x));
    if isempty(x)
        continue
    end
    Group(end+1,1) = label;
    N(end+1,1) = numel(x);
    MeanDelta(end+1,1) = mean(x);
    MedianDelta(end+1,1) = median(x);
    SDDelta(end+1,1) = std(x);
    N_above(end+1,1) = sum(x > 0);
    N_below(end+1,1) = sum(x < 0);
    N_equal(end+1,1) = sum(x == 0);

    if numel(x) >= 2 && std(x) > 0
        [~, p, ci] = ttest(x,0,'Alpha',0.05);
    elseif numel(x) >= 2 && all(x == 0)
        p = 1; ci = [0 0];
    else
        p = NaN; ci = [NaN NaN];
    end
    P_ttest(end+1,1) = p;
    CI_Lower(end+1,1) = ci(1);
    CI_Upper(end+1,1) = ci(2);
    if all(x == 0)
        P_signrank(end+1,1) = 1;
    else
        try
            P_signrank(end+1,1) = signrank(x,0);
        catch
            P_signrank(end+1,1) = NaN;
        end
    end
end

Within = table(Group,N,MeanDelta,MedianDelta,SDDelta,CI_Lower,CI_Upper, ...
    P_ttest,P_signrank,N_above,N_below,N_equal);
Within.P_ttest_Holm = local_holm(Within.P_ttest);

% Restrict independent-group contrasts to interpretable matched comparisons.
pairs = { ...
    'GCaMP8m whole-cell','GCaMP6s','G8m WC minus G6s WC'; ...
    'GCaMP8m whole-cell','GCaMP8m cell-attached','G8m WC minus G8m CA'};
Comparison = strings(0,1); N1 = zeros(0,1); N2 = zeros(0,1);
MeanDiff = zeros(0,1); CI_Lower = zeros(0,1); CI_Upper = zeros(0,1);
P_Welch = zeros(0,1); P_ranksum = zeros(0,1); P_perm_exact = zeros(0,1);

for k = 1:size(pairs,1)
    g1 = string(pairs{k,1}); g2 = string(pairs{k,2});
    x = CVall.DeltaR2CV(string(CVall.Condition) == g1);
    y = CVall.DeltaR2CV(string(CVall.Condition) == g2);
    x = x(isfinite(x)); y = y(isfinite(y));
    if isempty(x) || isempty(y)
        continue
    end
    Comparison(end+1,1) = string(pairs{k,3});
    N1(end+1,1) = numel(x); N2(end+1,1) = numel(y);
    MeanDiff(end+1,1) = mean(x) - mean(y);

    if numel(x) >= 2 && numel(y) >= 2 && ...
            (std(x) > 0 || std(y) > 0)
        [~,p,ci] = ttest2(x,y,'Vartype','unequal','Alpha',0.05);
    else
        p = NaN; ci = [NaN NaN];
    end
    P_Welch(end+1,1) = p;
    CI_Lower(end+1,1) = ci(1); CI_Upper(end+1,1) = ci(2);
    try
        P_ranksum(end+1,1) = ranksum(x,y);
    catch
        P_ranksum(end+1,1) = NaN;
    end
    P_perm_exact(end+1,1) = local_exact_permutation(x,y);
end

Between = table(Comparison,N1,N2,MeanDiff,CI_Lower,CI_Upper, ...
    P_Welch,P_ranksum,P_perm_exact);
Between.P_Welch_Holm = local_holm(Between.P_Welch);

fprintf('\n====================================================\n');
fprintf('PAIRED PREDICTIVE ADVANTAGE: DELTA CV R2\n');
fprintf('DeltaR2CV = CV R2(signal-only) - CV R2(AP-only)\n');
fprintf('Unit of inference: neuron; one paired difference per cell.\n');
fprintf('Positive values favor the non-AP signal.\n');
fprintf('====================================================\n');
disp(Within)
fprintf('\nBetween-group comparisons of cell-level DeltaR2CV:\n');
disp(Between)
fprintf('CI = 95%% confidence interval for the mean difference.\n');
fprintf('Primary p: within-group one-sample t test; between-group Welch test.\n');
fprintf('Holm adjustments apply within each table (separate test families).\n');
fprintf('Signrank/ranksum/permutation p-values are sensitivity analyses.\n');
fprintf('Exact permutation is unadjusted and tests exchangeability between groups.\n');
fprintf('====================================================\n');
end

function adj = local_holm(p)
adj = nan(size(p));
valid = find(isfinite(p));
if isempty(valid), return; end
[ps, order] = sort(p(valid));
m = numel(ps);
corrected = cummax(ps .* (m:-1:1)');
corrected = min(corrected,1);
adj(valid(order)) = corrected;
end

function p = local_exact_permutation(x,y)
% Exact two-sided permutation p for a difference in sample means.
% Returns NaN if too many permutations or insufficient observations.
x = x(:); y = y(:);
a = numel(x); b = numel(y); nt = a+b;
p = NaN;
if a < 2 || b < 2, return; end
nCombinations = exp(gammaln(nt+1)-gammaln(a+1)-gammaln(b+1));
if nCombinations > 100000, return; end
allValues = [x;y];
comb = nchoosek(1:nt,a);
selected = sum(allValues(comb),2);
permutedDifferences = selected./a - (sum(allValues)-selected)./b;
observed = mean(x)-mean(y);
p = mean(abs(permutedDifferences) >= abs(observed)-1e-12);
end
