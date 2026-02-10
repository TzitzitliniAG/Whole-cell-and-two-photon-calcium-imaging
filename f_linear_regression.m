%Tzitzitlini Alejandre ---- last update 2/10/2026
function [fits,gof,mdl,yCalc1,Rsq_all] = f_linear_regression (filter_burst_seconds,filter_ca_amp_per_burst)    

x = filter_burst_seconds;
y = filter_ca_amp_per_burst;
% Fit models
[fits.linear, gof.linear] = fit(x(:), y(:), 'poly1');  % Linear
[fits.quadratic, gof.quadratic] = fit(x(:), y(:), 'poly2');  % Quadratic
[fits.expon, gof.expon] = fit(x(:), y(:), 'exp1');   % Exponenti

mdl = fitlm(x, y);
X = [ones(length(x),1) x];
b = X\y;
yCalc1 = X*b;
Rsq_all = 1 - sum((y - yCalc1).^2)/sum((y - mean(y)).^2);
end