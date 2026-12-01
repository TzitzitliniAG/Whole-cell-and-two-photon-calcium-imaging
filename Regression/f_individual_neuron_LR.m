function [SlopeTable] = f_individual_neuron_LR(FIT)
% f_individual_neuron_LR
% Individual-neuron linear regressions of raw DeltaF/F amplitude versus
% suprathreshold duration, with events color-coded as:
%   Single AP  = black
%   Burst APs  = red
%   Plateau    = green
%
% Required fields:
%   FIT{i}.x_halfwidth
%   FIT{i}.y
%   FIT{i}.SingleAP.time,  FIT{i}.SingleAP.amp
%   FIT{i}.burstAPs.time,  FIT{i}.burstAPs.amp
%   FIT{i}.plateau.time,   FIT{i}.plateau.amp

nCells = numel(FIT);

slope     = nan(nCells,1);
slope_SE  = nan(nCells,1);
CI_low    = nan(nCells,1);
CI_high   = nan(nCells,1);
intercept = nan(nCells,1);
Rsq       = nan(nCells,1);
N         = nan(nCells,1);

% Plot parameters
sz_all     = 20;
sz_single  = 50;
sz_burst   = 20;
sz_plateau = 20;

figure;

for i = 1:nCells

    % =========================================================
    % Data used for the regression: ALL events for this neuron
    % =========================================================
    x = FIT{i}.x_halfwidth(:);
    y = FIT{i}.y(:);   % raw DeltaF/F amplitude

    good = isfinite(x) & isfinite(y);
    x = x(good);
    y = y(good);

    % Skip neurons without enough observations for linear regression
    if numel(x) < 2 || numel(unique(x)) < 2
        warning('Neuron %d does not have enough valid data for regression.',i)
        continue
    end
    x50 = x / 50;
    mdl = fitlm(x50,y);

    slope(i)     = mdl.Coefficients.Estimate(2);
    slope_SE(i)  = mdl.Coefficients.SE(2);
    intercept(i) = mdl.Coefficients.Estimate(1);
    Rsq(i)       = mdl.Rsquared.Ordinary;
    N(i)         = numel(x);

    CI = coefCI(mdl);
    CI_low(i)  = CI(2,1);
    CI_high(i) = CI(2,2);

    % =========================================================
    % Plot
    % =========================================================
    subplot(3,3,i)
    hold on

    % All events in light gray as background
    hAll = scatter(x,y,sz_all,'o', ...
        'MarkerEdgeColor',[0.70 0.70 0.70]);

    % Single AP: black
    hSingle = scatter(FIT{i}.SingleAP.time(:), ...
        FIT{i}.SingleAP.amp(:), ...
        sz_single,'o', ...
        'MarkerEdgeColor','k', ...
        'LineWidth',1.0);

    % Burst APs: red
    hBurst = scatter(FIT{i}.burstAPs.time(:), ...
        FIT{i}.burstAPs.amp(:), ...
        sz_burst,'o', ...
        'MarkerEdgeColor','r', ...
        'LineWidth',1.0);

    % Plateau: green
    hPlateau = scatter(FIT{i}.plateau.time(:), ...
        FIT{i}.plateau.amp(:), ...
        sz_plateau,'o', ...
        'MarkerEdgeColor','g', ...
        'LineWidth',1.0);

    % Regression fit + 95% CI
    xx = linspace(min(x),max(x),100)';
    [ypred,yCI] = predict(mdl,xx/50);

    hFit = plot(xx,ypred,'k-','LineWidth',1.5);
    hCI1 = plot(xx,yCI(:,1),'k--','LineWidth',0.8);
    plot(xx,yCI(:,2),'k--','LineWidth',0.8);

    xlabel('Suprathreshold duration (ms)')
    ylabel('\DeltaF/F amplitude')
    
    title(sprintf('Neuron %d: \\beta = %.2f/50 ms, R^2 = %.2f', ...
    i,slope(i),Rsq(i)))

    xlim([-10 max(x)+30]) 
    ylim([-0.2 max(y)+0.2]) 

    % Show the color code only once to avoid repeated legends
    if i == 1
        legend([hAll hSingle hBurst hPlateau hFit hCI1], ...
            {'All events','Single AP','Burst APs','Plateau', ...
             'Linear fit','95% CI'}, ...
            'Location','best','Box','off')
    end
end

SlopeTable = table((1:nCells)', ...
    N, ...
    slope, ...
    slope_SE, ...
    CI_low, ...
    CI_high, ...
    intercept, ...
    Rsq, ...
    'VariableNames', ...
    {'Neuron','N','Slope_per50ms','SlopeSE_per50ms', ...
     'CI_low','CI_high','Intercept','R2'});

end
