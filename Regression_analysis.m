
Dir.Data = [pwd '\Data_response\'];
addpath([pwd '\Regression\'])
% Find all matching .mat files
files = dir(fullfile(Dir.Data, 'Awake_CC_GCamp8m_*.mat')); % Awake_VC_GCamp8m_* ; Tigre_GCamp6s_th_*
% Number of files
nCells = numel(files);
% Load all files
%D = cell(nCells, 1);
for m = 1:nCells
    fn = fullfile(files(m).folder, files(m).name);
    D{m,1} = load(fn);
end
clear fn m files

for m = 1:nCells
th(m,1) = D{m,1}.Filter.threshold;
end
%% DeltaF/F
for i = 1:nCells
rCell(i) = D{i,1}.patched_cell;
deltaf_f{i,1} = D{i,1}.deltaf_f(rCell(i),:);
max_deltaf_f(i)= max(deltaf_f{i,1});
end 
%% ============================================================
% Convert all event amplitudes back to DeltaF/F units
% ============================================================
FIT = f_correct_classification (D,max_deltaf_f);

%% FIGURE:  all per neuron (Suprathreshold duration (ms) vs Calcium DeltaF/F amplitude)
sz = 60;
Var.limX1 = -50;  % Gcamp8_duration_LR=-50;  Gcamp8_duration_QR=-50;   Gcamp6 = -50
Var.limX2 = 500;  % Gcamp8_duration_LR=650;  Gcamp8_duration_QR=650;   Gcamp6 = 600
Var.limY1 = -0.2; % Gcamp8_duration_LR=-0.3; Gcamp8_duration_QR=-0.3;  Gcamp6 = -0.5
Var.limY2 = 2.5;  % Gcamp8_duration_LR=3;    Gcamp8_duration_QR=2.2;   Gcamp6 = 4.5

figure; hold on
%subplot (1,2,1); hold on
for i = 1:nCells
    scatter(FIT{i}.x_halfwidth,FIT{i}.y,sz)
end
xlim([Var.limX1 Var.limX2])
ylim([Var.limY1 Var.limY2])
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
 %saveas(gcf,'amp_Gcamp8m.emf')
 %saveas(gcf,'amp_Gcamp8m.svg')

%%
% PLOT PER DURATION CATEGORY
figure; hold on
for i = 1:nCells
    scatter(FIT{i}.x_halfwidth, FIT{i}.y,20,'k','o')
    scatter(FIT{i}.SingleAP.time,FIT{i}.SingleAP.amp,sz+50,'k','o')
    scatter(FIT{i}.burstAPs.time, FIT{i}.burstAPs.amp,sz,'r','o')
    scatter(FIT{i}.plateau.time, FIT{i}.plateau.amp,sz,'g','o')
end
xlabel('Suprathreshold duration (ms)')
ylabel('DeltaF/F amplitude')
xlim([Var.limX1 Var.limX2])
ylim([Var.limY1 Var.limY2])
legend('Single AP','Burst APs','Plateau')
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'amp_singleAP_Gcamp.emf')

%% FIGURE:  all per neuron (AP number (ms) vs Calcium DeltaF/F amplitude)
sz = 50;
Var.limX3 = 0;     % Gcamp8_AP_QR_CA=-1;    Gcamp6 = -1
Var.limX4 = 11;     % Gcamp8_AP_QR_CA=-10;  Gcamp6 = 30
Var.limY3 = -0.2;   % Gcamp8_AP_QR_CA=-0.2; Gcamp6 = -0.5
Var.limY4 = 2.5;    % Gcamp8_AP_QR_CA=1.1;  Gcamp6 = 4.5

figure; hold on
for i = 1:nCells
    scatter(FIT{i}.x_APs,FIT{i}.y,sz)
end
xlim([Var.limX3 Var.limX4])
ylim([Var.limY3 Var.limY4])
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'numAP_per neuron.emf')
% PLOT PER DURATION CATEGORY
figure; hold on
for i = 1:nCells
    %%{
    for p = 1:size(D{i}.plateau.rows,1)
    select_rows_plateau = D{i}.plateau.rows(p);
    scatter(FIT{i}.x_APs(select_rows_plateau), FIT{i}.y(select_rows_plateau),sz,'g','o')
   end
   % %}
 %%{ 
    for a = 1:size(D{i}.burstAPs.rows,1)
    select_rows_APs = D{i}.burstAPs.rows(a);
    scatter(FIT{i}.x_APs(select_rows_APs), FIT{i}.y(select_rows_APs),sz,'r','o')
    end
 %%}
end
xlabel('Number of APs')
ylabel('DeltaF/F amplitude')
legend('all','Plateau')
xlim([Var.limX3 Var.limX4])
ylim([Var.limY3 Var.limY4])
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'numAP_perEvent1.emf')
%%  FIGURE: amplitude in jitter scatter plot
amp.T_amp = f_event_amp_table (FIT);
amp.lme_amp = fitlme(amp.T_amp, ...
    'Amp ~ EventType + (1|Neuron)', ...
    'FitMethod','REML');
disp(amp.lme_amp)
disp(amp.lme_amp.Coefficients)

amp.anova = anova(amp.lme_amp);
disp(amp.anova)
% Confirm coefficient order first
disp(amp.lme_amp.Coefficients)
% ============================================================
% Overall effect of EventType
% ============================================================
idxEvent = string(amp.anova.Term) == "EventType";

amp.F_EventType  = amp.anova.FStat(idxEvent);
amp.DF1_EventType = amp.anova.DF1(idxEvent);
amp.DF2_EventType = amp.anova.DF2(idxEvent);
amp.p_EventType   = amp.anova.pValue(idxEvent);
fprintf('\n============================================\n')
fprintf('OVERALL EVENT-TYPE EFFECT\n')
fprintf('============================================\n')
fprintf('F(%d,%d) = %.2f\n', ...
    amp.DF1_EventType, ...
    amp.DF2_EventType, ...
    amp.F_EventType);
fprintf('p = %.3e\n',amp.p_EventType)
fprintf('===========================================\n')

% Expected:
% 1 = Intercept (Single AP)
% 2 = Burst - Single AP
% 3 = Plateau - Single AP
% Burst vs Single AP
[amp.p_Single_Burst,~,~,~] = coefTest(amp.lme_amp,[0 1 0]);
% Plateau vs Single AP
[amp.p_Single_Plateau,~,~,~] = coefTest(amp.lme_amp,[0 0 1]);
% Plateau vs Burst
[amp.p_Burts_Plateau,~,~,~] = coefTest(amp.lme_amp,[0 -1 1]);

fprintf('Single AP vs Burst:   p = %.4g\n',amp.p_Single_Burst)
fprintf('Single AP vs Plateau: p = %.4g\n',amp.p_Single_Plateau)
fprintf('Burst vs Plateau:     p = %.4g\n',amp.p_Burts_Plateau)
% ============================================================
% Holm correction across the 3 pairwise comparisons
% ============================================================
amp.pRaw = [ ...
    amp.p_Single_Burst; ...
    amp.p_Single_Plateau; ...
    amp.p_Burts_Plateau];
amp.m = numel(amp.pRaw);
% Sort p-values
[amp.pSort,amp.sortIdx] = sort(amp.pRaw);
% Holm adjustment
amp.pHolmSort = nan(amp.m,1);
for k = 1:amp.m
    amp.pHolmSort(k) = (amp.m-k+1) * amp.pSort(k);
end
% Enforce monotonicity
amp.pHolmSort = cummax(amp.pHolmSort);
% Cannot exceed 1
amp.pHolmSort(amp.pHolmSort > 1) = 1;
% Return to original comparison order
amp.pHolm = nan(amp.m,1);
amp.pHolm(amp.sortIdx) = amp.pHolmSort;

amp.pHolm_Single_Burst   = amp.pHolm(1);
amp.pHolm_Single_Plateau = amp.pHolm(2);
amp.pHolm_Burst_Plateau  = amp.pHolm(3);

fprintf('\nHolm-corrected pairwise comparisons:\n')
fprintf('Single AP vs Burst:   pHolm = %.4g\n', ...
    amp.pHolm_Single_Burst)
fprintf('Single AP vs Plateau: pHolm = %.4g\n', ...
    amp.pHolm_Single_Plateau)

fprintf('Burst vs Plateau:     pHolm = %.4g\n', ...
    amp.pHolm_Burst_Plateau)
%%  FIGURE: amplitude in jitter scatter plot
figure; hold on
par.jitter = 0.25;
par.sz = 30;
% One color per neuron
colors = lines(nCells);
for i = 1:nCells
    c = colors(i,:);
    % Single AP
    Var.y1 = FIT{i}.SingleAP.amp;
    Var.x1 = 1 + (rand(size(Var.y1)) - 0.5) * 2 * par.jitter;
    scatter(Var.x1,Var.y1,par.sz, ...
        'MarkerEdgeColor',c, ...
        'MarkerFaceAlpha',0.2)
    % Burst
    Var.y2 = FIT{i}.burstAPs.amp;
    Var.x2 = 2 + (rand(size(Var.y2)) - 0.5) * 2 * par.jitter;
    scatter(Var.x2,Var.y2,par.sz, ...
        'MarkerEdgeColor',c, ...
        'MarkerFaceAlpha',0.2)
    % Plateau
    Var.y3 = FIT{i}.plateau.amp;
    Var.x3 = 3 + (rand(size(Var.y3)) - 0.5) * 2 * par.jitter;
    scatter(Var.x3,Var.y3,par.sz, ...
        'MarkerEdgeColor',c, ...
        'MarkerFaceAlpha',0.2)
end
xticks([1 2 3])
xticklabels({'Single AP','Burst','Plateau'})
ylabel('\DeltaF/F amplitude')

xlim([0.5 3.5])
ylim([Var.limY1 Var.limY2])
%-------------------------------------------------------------------
amp.medSingle  = nan(nCells,1);
amp.medBurst   = nan(nCells,1);
amp.medPlateau = nan(nCells,1);
hold on
for i = 1:nCells
    amp.medSingle(i) = median( ...
        FIT{i}.SingleAP.amp,'omitnan');
    amp.medBurst(i) = median( ...
        FIT{i}.burstAPs.amp,'omitnan');
    amp.medPlateau(i) = median( ...
        FIT{i}.plateau.amp,'omitnan');

plot(1,amp.medSingle(i),'ko', ...
    'MarkerSize',5, ...
    'MarkerFaceColor','k')
plot(2,amp.medBurst(i),'ko', ...
    'MarkerSize',5, ...
    'MarkerFaceColor','k')
plot(3,amp.medPlateau(i),'ko', ...
    'MarkerSize',5, ...
    'MarkerFaceColor','k')
end
% Formatting
xlim([0.5 3.5])
text(0.60,4.20, ...
    sprintf('Event type: F(%d,%d)=%.1f, p<0.0001', ...
    amp.DF1_EventType, ...
    amp.DF2_EventType, ...
    amp.F_EventType), ...
    'FontSize',9);
yline (0,'--')
 set(gcf,'pos',[1000 500 200 200]) %(X,Y,L,H)
% saveas(gcf,'jitter_amp.emf')
fprintf('medSingle  = %.2f\n',median(amp.medSingle,'omitnan'))
fprintf('medBurst = %.2f\n',median(amp.medBurst,'omitnan'))
fprintf('medPlateau = %.2f\n',median(amp.medPlateau,'omitnan'))
%% ============================================================
% LEVEL 1
% Individual neuron regressions
% Standardized beta = effect size / strength of association.
SlopeTable = f_individual_neuron_LR (FIT);
set(gcf,'pos',[500 100 600 500]) %(X,Y,W,H)
% saveas(gcf,'Per neuron FIT.emf')
disp(' ')
disp('===== INDIVIDUAL NEURON REGRESSIONS =====')
disp(SlopeTable)
%% ============================================================
% Build event-level dataset
% ============================================================
T_events = f_event_lavel_table (FIT); 
%% ============================================================
% Plot standardized beta: HW vs AP number
%The important feature is that half-width and AP number are entered simultaneously. 
% Therefore each coefficient describes what that variable contributes while statistically 
% accounting for the other one. 
% A z-score means that instead of measuring milliseconds, 
% APs, or ΔF/F, everything is expressed as standard deviations from its own
% mean. Then the model becomes conceptually: ZΔF/F​=βHW​ ZHW​+βAP ​ZAP​
% ============================================================
% UNIQUE CONTRIBUTION OF HALF-WIDTH AND AP NUMBER
ContributionTable = f_standardize_beta (FIT);
disp(' ')
disp('===== standardize_beta =====')
disp(ContributionTable)
% Exclude cells where regression could not be estimated
valid = ...
    isfinite(ContributionTable.p_HW) & ...
    isfinite(ContributionTable.p_AP);

S_beta.neurons = ContributionTable.Neuron(valid);
S_beta.HW = ContributionTable.beta_HW(valid);
S_beta.AP = ContributionTable.beta_AP(valid);

% Within-neuron standardization -----------------------------------------
T_events.DurationZ_W = nan(height(T_events),1);
T_events.APsZ_W      = nan(height(T_events),1);
T_events.AmpZ_W      = nan(height(T_events),1);

neurons = categories(T_events.Neuron);
for i = 1:numel(neurons)
    idx = T_events.Neuron == neurons{i};
    T_events.DurationZ_W(idx) = zscore(T_events.Duration(idx));
    T_events.APsZ_W(idx)      = zscore(T_events.APs(idx));
    T_events.AmpZ_W(idx)      = zscore(T_events.Amp(idx));
end
% LME using within-neuron standardized variables--------------------------
lme_Zwithin = fitlme(T_events, ...
    'AmpZ_W ~ DurationZ_W + APsZ_W + (1|Neuron)', ...
    'FitMethod','REML');
disp(lme_Zwithin.Coefficients)
coefZ = lme_Zwithin.Coefficients;

S_beta.iDur = strcmp(coefZ.Name,'DurationZ_W');
S_beta.iAP  = strcmp(coefZ.Name,'APsZ_W');

S_beta.beta = [ ...
    coefZ.Estimate(S_beta.iDur), ...
    coefZ.Estimate(S_beta.iAP)];

S_beta.CI_low = [ ...
    coefZ.Lower(S_beta.iDur), ...
    coefZ.Lower(S_beta.iAP)];

S_beta.CI_high = [ ...
    coefZ.Upper(S_beta.iDur), ...
    coefZ.Upper(S_beta.iAP)];

%% ============================================================
% 1. Individual-neuron standardized betas PLOT
% ============================================================
figure; hold on
%valid = isfinite(S_beta.HW) & isfinite(S_beta.AP);
for i = 1:numel(S_beta.HW)
    plot([1 2], [S_beta.HW(i) S_beta.AP(i)], ...
        '-o', 'Color',[0.65 0.65 0.65], ...
        'LineWidth',1.2, ...
        'MarkerSize',2, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',[0.45 0.45 0.45]);
end
% 2. Population LME standardized betas + 95% CI---------------------
hLME = errorbar([1 2], ...
    S_beta.beta, ...
    S_beta.beta-S_beta.CI_low, ...
    S_beta.CI_high-S_beta.beta, ...
    'o','LineWidth',2, ...
    'MarkerSize',4, ...
    'MarkerFaceColor','k', ...
    'MarkerEdgeColor','k', ...
    'Color','k');
% Formatting------------------------------------------------------------
xlim([0.7 2.3])
%xticks([1 2])
%xticklabels({ ...
%    'Suprathreshold duration', ...
%    'AP number'})
ylabel('Standardized \beta')
title('Relative association with calcium amplitude')
% Legend-------------------------------------------------------------
% Dummy handle representing individual neurons
hNeuron = plot(nan,nan,'-o', ...
    'Color',[0.65 0.65 0.65], ...
    'MarkerFaceColor','w', ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'LineWidth',1.2, ...
    'MarkerSize',2);
% saveas(gcf,'standarized.emf')
 set(gcf,'pos',[1000 500 200 200]) %(X,Y,L,H)
%% ============================================================
% Plot partial R2: HW vs AP number 
% If the prediction improves dramatically, 
% half-width contains information about calcium amplitude 
% that AP number alone could not explain.
% ============================================================
PartialR2.HW = ContributionTable.partialR2_HW(valid);
PartialR2.AP = ContributionTable.partialR2_AP(valid);

figure; hold on
% Individual neurons
for i = 1:numel(PartialR2.HW)
    plot([1 2], [PartialR2.HW(i) PartialR2.AP(i)], ...
        '-o','Color',[0.65 0.65 0.65], ...
        'LineWidth',1.2, ...
        'MarkerSize',2, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',[0.45 0.45 0.45]);
end
% Median across neurons
PartialR2.med_HW = median(PartialR2.HW,'omitnan');
PartialR2.med_AP = median(PartialR2.AP,'omitnan');
plot(1,PartialR2.med_HW,'ko', ...
    'MarkerSize',6, ...
    'MarkerFaceColor','k')
plot(2,PartialR2.med_AP,'ko', ...
    'MarkerSize',6, ...
    'MarkerFaceColor','k')
% Formatting
xlim([0.7 2.3])
%xticks([1 2])
%xticklabels({'Suprathreshold duration','AP number'})
ylabel('Partial R^2')
ylim([0 1])

set(gcf,'pos',[1000 500 200 200]) %(X,Y,L,H)
% saveas(gcf,'partialR.emf')
%%------------------------------------------------------------------------------
[S_beta.p,~,S_beta.stats] = signrank(S_beta.HW,S_beta.AP);
[PartialR2.p,~,PartialR2.stats] = signrank(PartialR2.HW,PartialR2.AP);

fprintf('\nStandardized beta comparison:\n')
fprintf('p = %.4g\n',S_beta.p)

fprintf('\nPartial R2 comparison:\n')
fprintf('p = %.4g\n',PartialR2.p)

fprintf('\nMedian beta HW  = %.3f\n',median(S_beta.HW))
fprintf('Median beta AP  = %.3f\n',median(S_beta.AP))

fprintf('\nMedian partial R2 HW = %.3f\n',median(PartialR2.HW))
fprintf('Median partial R2 AP = %.3f\n',median(PartialR2.AP))

%% ============================================================
% figure
% Raw DeltaF/F vs duration + population linear LME
%% Model:
% Amp ~ Duration50 + (1 + Duration50|Neuron)
%%=============================================================
%%
% Scale duration so coefficient = effect per 50 ms
T_events.Duration50 = T_events.Duration / 50;
% LME
lme_duration50 = fitlme(T_events,...
    'Amp ~ Duration50 + APs + (1|Neuron)',...
    'FitMethod','REML');
disp(lme_duration50)
disp(lme_duration50.Coefficients)
%%--------------------------------------------------------------------------
%% Amplitude vs duration linear
%% ------------------------------------------------------------------------
lme_RS = fitlme(T_events, ...
    'Amp ~ Duration50 + APs + (1 + Duration50|Neuron)', ...
    'FitMethod','REML');
disp(lme_RS)
disp(lme_RS.Coefficients)
Tquad = lme_RS.Variables;
% Duration is currently in units of 50 ms
% Tplot.Duration50
lme_linear = fitlme(Tquad, ...
    'Amp ~ Duration50 + (1 + Duration50|Neuron)', ...
    'FitMethod','REML');
disp(lme_linear)

%% ============================================================
% Marginal and conditional R2 - Duration model
% Nakagawa/Johnson approach for random-slope LME
% ============================================================
% Fixed-effect-only predictions
Fixed.yFixed = predict( ...
    lme_linear, ...
    lme_linear.Variables, ...
    'Conditional',false);

% Variance explained by fixed effects
Fixed.varFixed = var(Fixed.yFixed,1);
% Random-effect covariance matrix and residual variance
[Fixed.psi,Fixed.mse] = covarianceParameters(lme_linear);

Fixed.G = Fixed.psi{1};     % covariance matrix: intercept + Duration50 slope

% Random-effect design matrix
Fixed.x = lme_linear.Variables.Duration50;
Fixed.Z = [ones(length(Fixed.x),1) Fixed.x];

% Observation-specific random-effect variance:
% z_i * G * z_i'
Fixed.varRandom_i = sum((Fixed.Z*Fixed.G).*Fixed.Z,2);
% Average random-effect variance across observations
Fixed.varRandom = mean(Fixed.varRandom_i);
% Residual variance
Fixed.varResidual = Fixed.mse;
% Marginal R2 = fixed effects only
linear.R2_marginal = ...
    Fixed.varFixed / ...
    (Fixed.varFixed + Fixed.varRandom + Fixed.varResidual);
% Conditional R2 = fixed + random effects
linear.R2_conditional = ...
    (Fixed.varFixed + Fixed.varRandom) / ...
    (Fixed.varFixed + Fixed.varRandom + Fixed.varResidual);

fprintf('\nDuration model:\n')
fprintf('Marginal R2    = %.3f\n',linear.R2_marginal)
fprintf('Conditional R2 = %.3f\n',linear.R2_conditional)
%% y = A + B*(1 - exp(-x/tau))e_linear)
% Convert duration back to ms
linear.x = Tquad.Duration50 * 50;
linear.y = Tquad.Amp;
% Prediction
% range--------------------------------------------------------------------
linear.xplot = linspace(min(linear.x),max(linear.x),300)';
linear.d50plot = linear.xplot / 50;
linear.Tpred = table;
linear.Tpred.Duration50 = linear.d50plot;
% Neuron must exist in prediction table because it is a grouping variable.
% It will NOT affect the prediction when Conditional = false.
linear.Tpred.Neuron = repmat(Tquad.Neuron(1),length(linear.xplot),1);
% Population-level fixed-effect prediction---------------------------------
[linear.yfit,linear.yCI] = predict(lme_linear,linear.Tpred,'Conditional',false);

% Plot
figure; hold on
% Raw measurements
scatter(linear.x,linear.y,25,'filled','MarkerFaceAlpha',0.25)
% 95% confidence interval
fill([linear.xplot; flipud(linear.xplot)], ...
    [linear.yCI(:,1); flipud(linear.yCI(:,2))], ...
    [0.8 0.8 0.8], ...
    'EdgeColor','none', ...
    'FaceAlpha',0.35)
% Population LME fit
plot(linear.xplot,linear.yfit,'k-','LineWidth',2.5)
xlabel('Suprathreshold duration (ms)')
ylabel('\DeltaF/F amplitude')

xlim([Var.limX1 Var.limX2])
ylim([Var.limY1 Var.limY2])
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'amp_linear.svg')

linear.beta = lme_linear.Coefficients.Estimate(2);
linear.pval = lme_linear.Coefficients.pValue(2);
linear.R2   = lme_linear.Rsquared.Ordinary;
linear.R2_adj = lme_linear.Rsquared.Adjusted;
linear.CI_low  = lme_linear.Coefficients.Lower(2);
linear.CI_high = lme_linear.Coefficients.Upper(2);

title(sprintf('Linear LME: \\beta = %.2f/50 ms, R^2 = %.2f', ...
    linear.beta,linear.R2))
fprintf('R2 = %.3f\n',linear.R2)
fprintf('Adjusted R2 = %.2f\n',linear.R2_adj)
fprintf('95%% CI = %.2f to %.2f\n',linear.CI_low,linear.CI_high)

%--------------------------------------------------------------------------
%% Amplitude vs duration quadratic
% ------------------------------------------------------------------------
Tquad.Duration50_sq = Tquad.Duration50.^2;
lme_quadratic = fitlme(Tquad, ...
['Amp ~ Duration50 + Duration50_sq + ' ...
'(1 + Duration50|Neuron)'], ...
'FitMethod','REML');
disp(lme_quadratic)
disp(lme_quadratic.Coefficients)
% ============================================================
% Use the same observations as the LME
Tquad = lme_quadratic.Variables;
% Duration in milliseconds
quad.x = Tquad.Duration50 * 50;
quad.y = Tquad.Amp;
% Remove invalid values
quad.good = isfinite(quad.x) & isfinite(quad.y);
quad.x = quad.x(quad.good);
quad.y = quad.y(quad.good);
% Saturating exponential model
% b(1) = A   : baseline
% b(2) = B   : increase from baseline to plateau
% b(3) = tau : time constant in ms
modelfun = @(b,x) ...
    b(1) + b(2).*(1 - exp(-x./b(3)));
% Starting values
quad.A0   = prctile(quad.y,5);
quad.B0   = prctile(quad.y,95) - quad.A0;
quad.tau0 = median(quad.x);
quad.beta0 = [quad.A0 quad.B0 quad.tau0];
% Fit
mdl_exp = fitnlm(quad.x,quad.y,modelfun,quad.beta0);
disp(mdl_exp)
disp(mdl_exp.Coefficients)
%%
exp.A   = mdl_exp.Coefficients.Estimate(1);
exp.B   = mdl_exp.Coefficients.Estimate(2);
exp.tau = mdl_exp.Coefficients.Estimate(3);

fprintf('\nSaturating exponential fit:\n')
fprintf('A = %.4f\n',exp.A)
fprintf('B = %.4f\n',exp.B)
fprintf('Plateau A+B = %.4f\n',exp.A+exp.B)
fprintf('tau = %.2f ms\n',exp.tau)
fprintf('R2 = %.4f\n',mdl_exp.Rsquared.Ordinary)
fprintf('Adjusted R2 = %.4f\n',mdl_exp.Rsquared.Adjusted)
fprintf('AIC = %.2f\n',mdl_exp.ModelCriterion.AIC)
fprintf('BIC = %.2f\n',mdl_exp.ModelCriterion.BIC)
%% Prediction
exp.xplot = linspace(min(quad.x),max(quad.x),400)';
[exp.yfit,exp.yCI] = predict(mdl_exp,exp.xplot);
% Plot----------------------------------------------------------
figure; hold on
scatter(quad.x,quad.y,25,'filled','MarkerFaceAlpha',0.25)
% 95% CI
fill([exp.xplot; flipud(exp.xplot)], ...
     [exp.yCI(:,1); flipud(exp.yCI(:,2))], ...
     [0.8 0.8 0.8], ...
     'EdgeColor','none', ...
     'FaceAlpha',1)
% Exponential fit
plot(exp.xplot,exp.yfit,'k', 'LineWidth',2.5)
xlabel('Suprathreshold duration (ms)')
ylabel('\DeltaF/F amplitude')
title(sprintf('\\tau = %.1f ms, R^2 = %.3f',exp.tau,mdl_exp.Rsquared.Ordinary))

xlim([Var.limX1 Var.limX2])
ylim([Var.limY1 Var.limY2])
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'fit_exp.svg')

%% ============================================================
% AP number vs calcium amplitude
% Burst + Plateau events
% Linear mixed-effects model
% Fixed effect: AP number
% Random effects: intercept + AP slope by neuron
% ============================================================
% Linear mixed-effects model
% ============================================================
Table_AP = f_LinearR_AP (FIT);
lme_AP = fitlme(Table_AP, ...
    'Amp ~ APs + (1 + APs|Neuron)', ...
    'FitMethod','REML');
disp(lme_AP)
disp(lme_AP.Coefficients)
%% ============================================================
% Marginal and conditional R2 - AP model
% ============================================================
% Fixed-effect-only predictions
Fixed_AP.y = predict(lme_AP, lme_AP.Variables, ...
    'Conditional',false);

% Variance from fixed effects
Fixed_AP.varFixed = var(Fixed_AP.y,1);
% Random-effect covariance + residual variance
[Fixed_AP.psi,Fixed_AP.mse] = covarianceParameters(lme_AP);
Fixed_AP.G_AP = Fixed_AP.psi{1};     % intercept + AP slope covariance

% Random-effect design matrix
Fixed_AP.x = lme_AP.Variables.APs;
Fixed_AP.Z = [ones(length(Fixed_AP.x),1) Fixed_AP.x];
% Observation-specific random-effect variance
Fixed_AP.varRandom_i = ...
    sum((Fixed_AP.Z*Fixed_AP.G_AP).*Fixed_AP.Z,2);
Fixed_AP.varRandom = mean(Fixed_AP.varRandom_i);
Fixed_AP.varResidual = Fixed_AP.mse;
% Marginal R2
linear_AP.R2_marginal = ...
    Fixed_AP.varFixed / ...
    (Fixed_AP.varFixed + Fixed_AP.varRandom + Fixed_AP.varResidual);
% Conditional R2
linear_AP.R2_conditional = ...
    (Fixed_AP.varFixed + Fixed_AP.varRandom) / ...
    (Fixed_AP.varFixed + Fixed_AP.varRandom + Fixed_AP.varResidual);

fprintf('\nAP model:\n')
fprintf('Marginal R2    = %.2f\n',linear_AP.R2_marginal)
fprintf('Conditional R2 = %.2f\n',linear_AP.R2_conditional)
%%
%% ============================================================
% Population LME prediction
% ============================================================
linear_AP.xplot = linspace( min(Table_AP.APs), max(Table_AP.APs), 200)';
linear_AP.Tpred = table;
linear_AP.Tpred.APs = linear_AP.xplot;
% Needed because Neuron is a grouping variable
% It does not contribute when Conditional = false
linear_AP.Tpred.Neuron = repmat(Table_AP.Neuron(1),length(linear_AP.xplot),1);
[linear_AP.yfit,linear_AP.yCI] = predict(lme_AP,linear_AP.Tpred, 'Conditional',false);
%% ============================================================
% Plot
% ============================================================
figure; hold on
for i = 1:nCells
    % Plateau 
    rows = FIT{i}.rows_plateau;
    scatter(FIT{i}.x_APs(rows),FIT{i}.y(rows), ...
        25,'filled','MarkerFaceColor',[0.5 0.5 0.5], ...
        'MarkerFaceAlpha',0.25)
    % Burst APs
    rows = FIT{i}.rowsBurst_AP;
    scatter(FIT{i}.x_APs(rows),FIT{i}.y(rows), ...
        25,'filled','MarkerFaceColor',[0.5 0.5 0.5], ...
        'MarkerFaceAlpha',0.25)
end
% 95% CI of population LME
fill( ...
    [linear_AP.xplot; flipud(linear_AP.xplot)], ...
    [linear_AP.yCI(:,1); flipud(linear_AP.yCI(:,2))], ...
    [0.8 0.8 0.8], ...
    'EdgeColor','none', ...
    'FaceAlpha',0.30)

% Population LME line
plot(linear_AP.xplot,linear_AP.yfit,'k-', 'LineWidth',2.5)
xlabel('Number of APs')
ylabel('\DeltaF/F amplitude')

%
linear_AP.beta_AP = lme_AP.Coefficients.Estimate(2);
linear_AP.p_AP    = lme_AP.Coefficients.pValue(2);
linear_AP.R2_AP = lme_AP.Rsquared.Ordinary;
linear_AP.CI_low  = lme_AP.Coefficients.Lower(2);
linear_AP.CI_high = lme_AP.Coefficients.Upper(2);

fprintf('\nAP number effect:\n')
fprintf('beta = %.2f DeltaF/F per AP\n',linear_AP.beta_AP)
fprintf('95%% CI = %.2f to %.2f\n',linear_AP.CI_low,linear_AP.CI_high)
fprintf('p = %.3e\n',linear_AP.p_AP)

title(sprintf('Linear LME: \\beta = %.2f \\DeltaF/F/AP', ...
    linear_AP.beta_AP,linear_AP.R2_AP))
title(sprintf('Linear LME: \\beta = %.2f, R^2 = %.2f', ...
     linear_AP.beta_AP,linear_AP.R2_AP))
xlim([Var.limX3 Var.limX4])
ylim([Var.limY3 Var.limY4])
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'numAP_linearR.svg')
%%
%% ============================================================
% AP number vs calcium amplitude
% Single AP + Burst AP events
%
% Fixed effect: AP number
% Random effects: intercept + AP slope by neuron
% ============================================================
Table_AP_B = f_LinearR_AP_SingleBurst(FIT);
lme_AP_B = fitlme(Table_AP_B, ...
    'Amp ~ APs + (1 + APs|Neuron)', ...
    'FitMethod','REML');
disp(lme_AP_B)
disp(lme_AP_B.Coefficients)
%% ============================================================
% Marginal and conditional R2 - AP model
% ============================================================
% Fixed-effect-only predictions
Fixed_AP_B.y = predict(lme_AP_B, lme_AP_B.Variables, ...
    'Conditional',false);

% Variance from fixed effects
Fixed_AP_B.varFixed = var(Fixed_AP_B.y,1);
% Random-effect covariance + residual variance
[Fixed_AP_B.psi,Fixed_AP_B.mse] = covarianceParameters(lme_AP_B);
Fixed_AP_B.G_AP = Fixed_AP_B.psi{1};     % intercept + AP slope covariance

% Random-effect design matrix
Fixed_AP_B.x = lme_AP_B.Variables.APs;
Fixed_AP_B.Z = [ones(length(Fixed_AP_B.x),1) Fixed_AP_B.x];
% Observation-specific random-effect variance
Fixed_AP_B.varRandom_i = ...
    sum((Fixed_AP_B.Z*Fixed_AP_B.G_AP).*Fixed_AP_B.Z,2);
Fixed_AP_B.varRandom = mean(Fixed_AP_B.varRandom_i);
Fixed_AP_B.varResidual = Fixed_AP_B.mse;
% Marginal R2
linear_AP_B.R2_marginal = ...
    Fixed_AP_B.varFixed / ...
    (Fixed_AP_B.varFixed + Fixed_AP_B.varRandom + Fixed_AP_B.varResidual);
% Conditional R2
linear_AP_B.R2_conditional = ...
    (Fixed_AP_B.varFixed + Fixed_AP_B.varRandom) / ...
    (Fixed_AP_B.varFixed + Fixed_AP_B.varRandom + Fixed_AP_B.varResidual);

fprintf('\nAP model:\n')
fprintf('Marginal R2    = %.2f\n',linear_AP_B.R2_marginal)
fprintf('Conditional R2 = %.2f\n',linear_AP_B.R2_conditional)
%% ============================================================
% Population LME prediction
linear_AP_B.xplot = linspace( ...
    min(Table_AP_B.APs), ...
    max(Table_AP_B.APs), ...
    200)';
linear_AP_B.Tpred = table;
linear_AP_B.Tpred.APs = linear_AP_B.xplot;

% Required because Neuron is a grouping variable.
% It does not contribute when Conditional = false.
linear_AP_B.Tpred.Neuron = repmat( ...
    Table_AP_B.Neuron(1), ...
    length(linear_AP_B.xplot),1);

[linear_AP_B.yfit,linear_AP_B.yCI] = predict( ...
    lme_AP_B, ...
    linear_AP_B.Tpred, ...
    'Conditional',false);
%% ============================================================
% Plot
% ============================================================
figure; hold on
% 95% CI first, so points remain visible
fill( ...
    [linear_AP_B.xplot; flipud(linear_AP_B.xplot)], ...
    [linear_AP_B.yCI(:,1); flipud(linear_AP_B.yCI(:,2))], ...
    [0.8 0.8 0.8], ...
    'EdgeColor','none', ...
    'FaceAlpha',0.30)

for i = 1:nCells
    % Single AP
    rows = FIT{i}.rows_single_AP(:);
    scatter(FIT{i}.x_APs(rows),FIT{i}.y(rows),30, 'o')

    % Burst APs
    rows = FIT{i}.rowsBurst_AP(:);
    scatter( FIT{i}.x_APs(rows),FIT{i}.y(rows), 30, 'o')

end
% Population LME line
plot(linear_AP_B.xplot, ...
    linear_AP_B.yfit, ...
    'k-', 'LineWidth',2.5)

xlabel('Number of APs')
ylabel('\DeltaF/F amplitude')

xlim([0 max(Table_AP_B.APs)+1])
ylim([-0.2  round(max(Table_AP_B.Amp+0.2),1)])
set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'fit_linear_APs_only.svg')

%-----------------------------------------------------------------------
linear_AP_B.beta_AP = lme_AP_B.Coefficients.Estimate(2);
linear_AP_B.p_AP    = lme_AP_B.Coefficients.pValue(2);
linear_AP_B.R2_AP = lme_AP_B.Rsquared.Ordinary;
linear_AP_B.CI_low  = lme_AP_B.Coefficients.Lower(2);
linear_AP_B.CI_high = lme_AP_B.Coefficients.Upper(2);

fprintf('\nAP number effect:\n')
fprintf('beta = %.2f DeltaF/F per AP\n',linear_AP_B.beta_AP)
fprintf('95%% CI = %.2f to %.2f\n',linear_AP_B.CI_low,linear_AP_B.CI_high)
fprintf('p = %.3e\n',linear_AP_B.p_AP)

title(sprintf('Linear LME: \\beta = %.2f \\DeltaF/F/AP', ...
    linear_AP_B.beta_AP,linear_AP_B.R2_AP))
title(sprintf('Linear LME: \\beta = %.2f, R^2 = %.2f', ...
     linear_AP_B.beta_AP,linear_AP_B.R2_AP))

%max_AP_B = max(Table_AP_B.Amp)*100/max(max_deltaf_f);
%%
figure; hold on
xlim([Var.limX3 Var.limX4])
ylim([Var.limY3 Var.limY4])


xline(max(Table_AP_B.APs)+1,'--k')
yline(round(max(Table_AP_B.Amp+0.2),1),'--k')

set(gcf,'pos',[1000 500 150 200]) %(X,Y,L,H)
%saveas(gcf,'APs_SCALE.svg')

%%
%% ============================================================
% MAXIMUM CALCIUM RESPONSE COMPARISON
% AP bursts versus plateau-containing events
% ============================================================
MaxResp = nan(nCells,5);

for i = 1:nCells
    single  = FIT{i}.SingleAP.amp(:);
    burst   = FIT{i}.burstAPs.amp(:);
    plateau = FIT{i}.plateau.amp(:);
    %single  = single(isfinite(single));
   % burst   = burst(isfinite(burst));
   % plateau = plateau(isfinite(plateau));

    AP_only = [single; burst];
    % Columns:
    % 1 = Maximum AP burst
    % 2 = Maximum plateau
    % 3 = Maximum AP-only event
    % 4 = Median AP burst
    % 5 = Median plateau

    if ~isempty(burst)
        MaxResp(i,1) = max(burst);
        MaxResp(i,4) = median(burst);
    end

    if ~isempty(plateau)
        MaxResp(i,2) = max(plateau);
        MaxResp(i,5) = median(plateau);
    end

    if ~isempty(AP_only)
        MaxResp(i,3) = max(AP_only);
    end
end
clear single burst plateau
%% Percentages (within each neuron)

% Maximum AP burst relative to maximum plateau
Pct.Burst_Plateau = 100 * MaxResp(:,1) ./ MaxResp(:,2);

% Maximum AP-only event relative to maximum plateau
Pct.APonly_Plateau = 100 * MaxResp(:,3) ./ MaxResp(:,2);

% Maximum AP burst relative to maximum calcium trace
Pct.Burst_Trace = 100 * MaxResp(:,1) ./ max_deltaf_f(:);

% Median AP burst relative to median plateau
Pct.Median = 100 * MaxResp(:,4) ./ MaxResp(:,5);

% Exclude invalid ratios and nonpositive denominators
Pct.Burst_Plateau(MaxResp(:,2)<=0) = NaN;
Pct.APonly_Plateau(MaxResp(:,2)<=0) = NaN;
Pct.Burst_Trace(max_deltaf_f(:)<=0) = NaN;
Pct.Median(MaxResp(:,5)<=0) = NaN;

%% Summary table

MaxResponseTable = table( ...
    (1:nCells)', ...
    MaxResp(:,1), MaxResp(:,2), ...
    Pct.Burst_Plateau, ...
    Pct.APonly_Plateau, ...
    Pct.Burst_Trace, ...
    Pct.Median, ...
    'VariableNames', { ...
    'Neuron','MaxBurst','MaxPlateau', ...
    'PctBurstPlateau','PctAPonlyPlateau', ...
    'PctBurstTrace','PctMedian'});

disp(MaxResponseTable)

%% Population summary: median and IQR across neurons

Results = [Pct.Burst_Plateau, ...
           Pct.APonly_Plateau, ...
           Pct.Burst_Trace, ...
           Pct.Median];

names = {'Max burst / max plateau', ...
         'Max AP-only / max plateau', ...
         'Max burst / max trace', ...
         'Median burst / median plateau'};

fprintf('\n===== MAXIMUM RESPONSE ANALYSIS =====\n')

for k = 1:size(Results,2)

    x = Results(:,k);
    x = x(isfinite(x) & x>=0);

    if ~isempty(x)
        fprintf('%s:\n', names{k});
        fprintf('Median = %.1f%%\n', median(x));
        fprintf('IQR = [%.1f, %.1f]%%\n', ...
            prctile(x,25), prctile(x,75));
        fprintf('n = %d neurons\n\n',numel(x));
    end
end

%% Paired plot: maximum AP burst vs plateau
figure; hold on
valid = isfinite(MaxResp(:,1)) & ...
        isfinite(MaxResp(:,2));

for i = find(valid)'
    plot([1 2],MaxResp(i,1:2),'-o', ...
        'Color',[0.65 0.65 0.65], ...
        'MarkerFaceColor','w');
end
xticks([1 2])
xticklabels({'AP burst','Plateau'})
ylabel('Maximum peak \DeltaF/F')
xlim([0.7 2.3])
set(gcf,'pos',[1000 500 200 200]) %(X,Y,L,H)
box off

%%  FIGURE: amplitude in jitter scatter plot Duration
dur.T_dur = f_event_duration_table (FIT);
dur.lme_amp = fitlme(dur.T_dur, ...
    'Duration ~ EventType + (1|Neuron)', ...
    'FitMethod','REML');
disp(dur.lme_amp)
disp(dur.lme_amp.Coefficients)

dur.anova = anova(dur.lme_amp);
disp(dur.anova)
% Confirm coefficient order first
disp(dur.lme_amp.Coefficients)
% ============================================================
% Overall effect of EventType
% ============================================================
idxEvent = string(dur.anova.Term) == "EventType";

dur.F_EventType  = dur.anova.FStat(idxEvent);
dur.DF1_EventType = dur.anova.DF1(idxEvent);
dur.DF2_EventType = dur.anova.DF2(idxEvent);
dur.p_EventType   = dur.anova.pValue(idxEvent);
fprintf('\n============================================\n')
fprintf('OVERALL EVENT-TYPE EFFECT\n')
fprintf('============================================\n')
fprintf('F(%d,%d) = %.2f\n', ...
    dur.DF1_EventType, ...
    dur.DF2_EventType, ...
    dur.F_EventType);
fprintf('p = %.3e\n',dur.p_EventType)
fprintf('===========================================\n')

% Expected:
% 1 = Intercept (Single AP)
% 2 = Burst - Single AP
% 3 = Plateau - Single AP
% Burst vs Single AP
[dur.p_Single_Burst,~,~,~] = coefTest(dur.lme_amp,[0 1 0]);
% Plateau vs Single AP
[dur.p_Single_Plateau,~,~,~] = coefTest(dur.lme_amp,[0 0 1]);
% Plateau vs Burst
[dur.p_Burts_Plateau,~,~,~] = coefTest(dur.lme_amp,[0 -1 1]);

fprintf('Single AP vs Burst:   p = %.4g\n',dur.p_Single_Burst)
fprintf('Single AP vs Plateau: p = %.4g\n',dur.p_Single_Plateau)
fprintf('Burst vs Plateau:     p = %.4g\n',dur.p_Burts_Plateau)
% ============================================================
% Holm correction across the 3 pairwise comparisons
% ============================================================
dur.pRaw = [ ...
    dur.p_Single_Burst; ...
    dur.p_Single_Plateau; ...
    dur.p_Burts_Plateau];
dur.m = numel(dur.pRaw);
% Sort p-values
[dur.pSort,dur.sortIdx] = sort(dur.pRaw);
% Holm adjustment
dur.pHolmSort = nan(dur.m,1);
for k = 1:dur.m
    dur.pHolmSort(k) = (dur.m-k+1) * dur.pSort(k);
end
% Enforce monotonicity
dur.pHolmSort = cummax(dur.pHolmSort);
% Cannot exceed 1
dur.pHolmSort(dur.pHolmSort > 1) = 1;
% Return to original comparison order
dur.pHolm = nan(dur.m,1);
dur.pHolm(dur.sortIdx) = dur.pHolmSort;

dur.pHolm_Single_Burst   = dur.pHolm(1);
dur.pHolm_Single_Plateau = dur.pHolm(2);
dur.pHolm_Burst_Plateau  = dur.pHolm(3);

fprintf('\nHolm-corrected pairwise comparisons:\n')
fprintf('Single AP vs Burst:   pHolm = %.4g\n', ...
    dur.pHolm_Single_Burst)
fprintf('Single AP vs Plateau: pHolm = %.4g\n', ...
    dur.pHolm_Single_Plateau)

fprintf('Burst vs Plateau:     pHolm = %.4g\n', ...
    dur.pHolm_Burst_Plateau)
%%  FIGURE: amplitude in jitter scatter plot
figure; hold on
par.jitter = 0.25;
par.sz = 30;
% One color per neuron
colors = lines(nCells);
for i = 1:nCells
    c = colors(i,:);
    % Single AP
    Var.y1 = FIT{i}.SingleAP.time;
    Var.x1 = 1 + (rand(size(Var.y1)) - 0.5) * 2 * par.jitter;
    scatter(Var.x1,Var.y1,par.sz, ...
        'MarkerEdgeColor',c, ...
        'MarkerFaceAlpha',0.2)
    % Burst
    Var.y2 = FIT{i}.burstAPs.time;
    Var.x2 = 2 + (rand(size(Var.y2)) - 0.5) * 2 * par.jitter;
    scatter(Var.x2,Var.y2,par.sz, ...
        'MarkerEdgeColor',c, ...
        'MarkerFaceAlpha',0.2)
    % Plateau
    Var.y3 = FIT{i}.plateau.time;
    Var.x3 = 3 + (rand(size(Var.y3)) - 0.5) * 2 * par.jitter;
    scatter(Var.x3,Var.y3,par.sz, ...
        'MarkerEdgeColor',c, ...
        'MarkerFaceAlpha',0.2)
end
xticks([1 2 3])
xticklabels({'Single AP','Burst','Plateau'})
ylabel('\DeltaF/F amplitude')

xlim([0.5 3.5])
%ylim([-0.5 4.5])
%-------------------------------------------------------------------
dur.medSingle  = nan(nCells,1);
dur.medBurst   = nan(nCells,1);
dur.medPlateau = nan(nCells,1);
hold on
for i = 1:nCells
    dur.medSingle(i) = median( ...
        FIT{i}.SingleAP.time,'omitnan');
    dur.medBurst(i) = median( ...
        FIT{i}.burstAPs.time,'omitnan');
    dur.medPlateau(i) = median( ...
        FIT{i}.plateau.time,'omitnan');

plot(1,dur.medSingle(i),'ko', ...
    'MarkerSize',5, ...
    'MarkerFaceColor','k')
plot(2,dur.medBurst(i),'ko', ...
    'MarkerSize',5, ...
    'MarkerFaceColor','k')
plot(3,dur.medPlateau(i),'ko', ...
    'MarkerSize',5, ...
    'MarkerFaceColor','k')
end
% Formatting
xlim([0.5 3.5])
text(0.60,4.20, ...
    sprintf('Event type: F(%d,%d)=%.1f, p<0.0001', ...
    dur.DF1_EventType, ...
    dur.DF2_EventType, ...
    dur.F_EventType), ...
    'FontSize',9);
yline (0,'--')
 set(gcf,'pos',[1000 500 100 200]) %(X,Y,L,H)
% saveas(gcf,'jitter_amp.emf')
fprintf('medSingle  = %.2f\n',median(dur.medSingle,'omitnan'))
fprintf('medBurst = %.2f\n',median(dur.medBurst,'omitnan'))
fprintf('medPlateau = %.2f\n',median(dur.medPlateau,'omitnan'))
%%
%    close all