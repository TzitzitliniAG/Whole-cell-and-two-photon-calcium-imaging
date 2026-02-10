%% Tzitzitlini Alejandre ---- last update 2/10/2026

%%  GCamp8m
%Dir.A = 'H:\Tzitzi\Pry_analisys\MatlabCode_pyr\Data';
%addpath (Dir.A)
addpath([pwd '\Data\'])
cell8m{1,1} = load('GCamp8mLinearR_4.mat');
cell8m{2,1} = load('GCamp8mLinearR_1.mat');
cell8m{3,1} = load('GCamp8mLinearR_2.mat');
cell8m{4,1} = load('GCamp8mLinearR_3.mat');

%% variables
fc = 0.3;
for i = 1:size(cell8m,1) 
GCamp8.binary_signal{i,1} = cell8m{i,1}.Gauss.binary_signal;
GCamp8.time_voltage{i,1} = cell8m{i,1}.Par_VR.time_voltage;
GCamp8.time_transients{i,1} = cell8m{i,1}.Par_Ca.time_transients;
GCamp8.APs_per_frame{i,1} = cell8m{i,1}.Par_VR.APs_per_frame;
%Gauss.norm_gauss_platou = cell8m{i,1}.Gauss.norm_gauss_platou;
%Par_Ca.frame_period = cell8m{i,1}.Par_Ca.frame_period;
GCamp8.Cal_sig{i,1} = cell8m{i,1}.Cal_sig';
%% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- Plateau --
[plateau8.smoothed{i,1},plateau8.resamp_smooth{i,1}] = f_EMA_smooth(GCamp8.binary_signal{i,1},GCamp8.Cal_sig{i,1},fc);
plateau8.corr_EMA(i,1) = corr(plateau8.resamp_smooth{i,1},GCamp8.Cal_sig{i,1});
%plateau8.cosine(i,1) = dot(plateau8.resamp_smooth{i,1},GCamp8.Cal_sig{i,1})/(norm(plateau8.resamp_smooth{i,1})*norm(GCamp8.Cal_sig{i,1}));

%% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- APs --
[APs8.smoothed{i,1},APs8.resamp_smooth{i,1}] = f_EMA_smooth(GCamp8.APs_per_frame{i,1},GCamp8.Cal_sig{i,1},fc);
APs8.corr_EMA(i,1) = corr(APs8.resamp_smooth{i,1},GCamp8.Cal_sig{i,1});
%APs8.cosine(i,1) = dot(APs8.resamp_smooth{i,1},GCamp8.Cal_sig{i,1})/(norm(APs8.resamp_smooth{i,1})*norm(GCamp8.Cal_sig{i,1}));
end
plateau8.resamp_smooth_shif{1,1} = circshift(plateau8.resamp_smooth{1,1},-2); % To plot only
%{
figure;
plot(GCamp8.time_voltage{1,1} , plateau8.smoothed{1,1} )
hold on
plot (GCamp8.time_transients{1,1} , plateau8.resamp_smooth_shif{1,1})
title ('Plateau smooth and resample')
%}
figure;
x1 = subplot(2,1,1);
hold on
plot (GCamp8.time_transients{1,1} ,GCamp8.Cal_sig{1,1} )
%plot(Par_VR.time_voltage, Gauss.norm_gauss_platou)
plot (GCamp8.time_transients{1,1} , plateau8.resamp_smooth_shif{1,1})
plot (GCamp8.time_voltage{1,1} , GCamp8.binary_signal{1,1} /10-0.15, 'k')
legend('calcium','Exponential Moving Average plateau')

%%
APs8.resamp_smooth_shif = circshift(APs8.resamp_smooth{1,1} ,-2); % To plot only
%{
figure;
plot(GCamp8.time_voltage, APs.smoothed)
hold on
plot (Par_Ca.time_transients, APs.resamp_smoothed)
title ('APs smooth and resample')
%}
x2 = subplot(2,1,2);
plot (GCamp8.time_transients{1,1} , GCamp8.Cal_sig{1,1} )
hold on
plot (GCamp8.time_transients{1,1} , APs8.resamp_smooth_shif)
plot(cell8m{1,1}.select_ones(1,:), cell8m{1,1}.select_ones(2,:)-1.1,'|','Markersize',10,'Color','K')
plot(cell8m{1,1}.Par_VR.time_voltage, cell8m{1,1}.recording_method,'Color','K')

legend('calcium','Exponential Moving Average APs')
linkaxes([x1 x2], 'x');
%ylim([-0.2 1.1])
xlim ([230 270])
% saveas(gcf,'traces.emf')
%% GCamp6s
%%
%Dir.C = 'H:\Tzitzi\Pry_analisys\Tigre_Gcamp6s';
%addpath (Dir.C)
cell6s{1,1} = load('Tigre_GCamp6sLinearR_1.mat');
cell6s{2,1} = load('Tigre_GCamp6sLinearR_2.mat');
cell6s{3,1} = load('Tigre_GCamp6sLinearR_3.mat');
%Dir.D = 'H:\Tzitzi\Pry_analisys\Gcamp6s';
%addpath (Dir.D)
cell6s{4,1} = load('GCamp6sLinearR_1.mat');
cell6s{5,1} = load('GCamp6sLinearR_2.mat');
cell6s{6,1} = load('GCamp6sLinearR_3.mat');

%% variables
for i = 1:size(cell6s,1) 
GCamp6.binary_signal{i,1} = cell6s{i,1}.Gauss.binary_signal;
GCamp6.time_voltage{i,1} = cell6s{i,1}.Par_VR.time_voltage;
GCamp6.time_transients{i,1} = cell6s{i,1}.Par_Ca.time_transients;
GCamp6.APs_per_frame{i,1} = cell6s{i,1}.Par_VR.APs_per_frame;
%Gauss.norm_gauss_platou = cell8m{i,1}.Gauss.norm_gauss_platou;
%Par_Ca.frame_period = cell8m{i,1}.Par_Ca.frame_period;
GCamp6.Cal_sig{i,1} = cell6s{i,1}.Cal_sig';

%% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- Plateau --
[plateau6.smoothed{i,1},plateau6.resamp_smooth{i,1}] = f_EMA_smooth(GCamp6.binary_signal{i,1},GCamp6.Cal_sig{i,1},fc);
plateau6.corr_EMA(i,1) = corr(plateau6.resamp_smooth{i,1},GCamp6.Cal_sig{i,1});
%plateau6.cosine(i,1) = dot(plateau6.resamp_smooth{i,1},GCamp6.Cal_sig{i,1})/(norm(plateau6.resamp_smooth{i,1})*norm(GCamp6.Cal_sig{i,1}));
%% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- APs --
[APs6.smoothed{i,1},APs6.resamp_smooth{i,1}] = f_EMA_smooth(GCamp6.APs_per_frame{i,1},GCamp6.Cal_sig{i,1},fc);
APs6.corr_EMA(i,1) = corr(APs6.resamp_smooth{i,1},GCamp6.Cal_sig{i,1});
%APs6.cosine(i,1) = dot(APs6.resamp_smooth{i,1},GCamp6.Cal_sig{i,1})/(norm(APs6.resamp_smooth{i,1})*norm(GCamp6.Cal_sig{i,1}));
end
c = 2;
plateau6.resamp_smooth_shif{c,1} = circshift(plateau6.resamp_smooth{c,1},-2); % To plot only
%{
figure;
plot(GCamp6.time_voltage{c,1} , plateau6.smoothed{c,1})
hold on
plot (GCamp6.time_transients{c,1} , plateau6.resamp_smooth_shif{c,1})
title ('Plateau smooth and resample')
%}
f1 = figure;
x1 = subplot(2,1,1);
hold on
plot (GCamp6.time_transients{c,1} ,GCamp6.Cal_sig{c,1})
%plot(Par_VR.time_voltage, Gauss.norm_gauss_platou)
plot (GCamp6.time_transients{c,1} , plateau6.resamp_smooth_shif{c,1})
plot (GCamp6.time_voltage{c,1} , GCamp6.binary_signal{c,1} /10-0.15, 'k')
legend('calcium','Exponential Moving Average plateau')

%%
APs6.resamp_smooth_shif = circshift(APs6.resamp_smooth{c,1} ,-2); % To plot only
%{
figure;
plot(GCamp8.time_voltage, APs.smoothed)
hold on
plot (Par_Ca.time_transients, APs.resamp_smoothed)
title ('APs smooth and resample')
%}
x2 = subplot(2,1,2);
plot (GCamp6.time_transients{c,1} , GCamp6.Cal_sig{c,1} )
hold on
plot (GCamp6.time_transients{c,1} , APs6.resamp_smooth_shif)
plot(cell6s{c,1}.select_ones(1,:), cell6s{c,1}.select_ones(2,:)-1.1,'|','Markersize',20, 'Color','k')
legend('calcium','Exponential Moving Average APs')
linkaxes([x1 x2], 'x');
ylim([-0.2 1.1])
xlim ([165 205])
%% STATISTIC
[~,plateau_comparison.p] = ttest2(plateau8.corr_EMA,plateau6.corr_EMA);
[~,APs.p] = ttest2(APs8.corr_EMA,APs6.corr_EMA);

plateau_comparison.concate = [plateau8.corr_EMA; plateau6.corr_EMA];
APs.concate = [APs8.corr_EMA; APs6.corr_EMA];

[~,p] = ttest( plateau_comparison.concate,APs.concate);
data = {plateau_comparison.concate APs.concate};
T = stats_table (data,1);

data_plateau = {plateau8.corr_EMA,plateau6.corr_EMA};
T_plateau = stats_table (data_plateau,1);
APs.concate = {APs8.corr_EMA; APs6.corr_EMA};
T_APs = stats_table (APs.concate,1);

figure;
subplot(1,2,1)
boxplot([plateau8.corr_EMA, APs8.corr_EMA])
hold on
plot (1, plateau8.corr_EMA,'^','MarkerSize',10,'MarkerEdgeColor','r')
plot (2, APs8.corr_EMA,'^','MarkerSize',10,'MarkerEdgeColor','r')
title(sprintf('fc = %.2f, m8 = %.2f, m6 = %.2f,SEM8 = %.2f, SEM6 = %.2f, p = %.3f)', ...
    fc,T_plateau.Mean(1),T_plateau.Mean(2),T_plateau.SEM(1),T_plateau.SEM(2), plateau_comparison.p));
ylim([0 1])
subplot(1,2,2)
boxplot([plateau6.corr_EMA, APs6.corr_EMA])
hold on
plot (1, plateau6.corr_EMA,'square','MarkerSize',10,'MarkerEdgeColor','k')
plot (2, APs6.corr_EMA,'square','MarkerSize',10,'MarkerEdgeColor','k')
xlim([0 3])
title(sprintf(['fc = %.2f, m8 = %.2f, m6 = %.2f,SEM8 = %.2f, SEM6 = %.2f, p = %.3f)'], ...
    fc,T_APs.Mean(1),T_APs.Mean(2),T_APs.SEM(1),T_APs.SEM(2), APs.p));
ylim([0 1])
saveas(gcf,'plots_PlateaAPs03.emf')
%%
APs.concate_cat = cat(1,APs.concate{:});
figure;
boxplot([plateau_comparison.concate,APs.concate_cat])
hold on
plot (1, plateau8.corr_EMA,'^','MarkerSize',10,'MarkerEdgeColor','r')
plot (2, APs8.corr_EMA,'^','MarkerSize',10,'MarkerEdgeColor','r')
plot (1, plateau6.corr_EMA,'square','MarkerSize',10,'MarkerEdgeColor','k')
plot (2, APs6.corr_EMA,'square','MarkerSize',10,'MarkerEdgeColor','k')

for i = 1:10
    plot([plateau_comparison.concate(i),APs.concate_cat(i)], '-')
hold on
end
title(sprintf('fc = 0.3 Hz, m8 = %.2f, m6 = %.2f,SEM8 = %.2f, SEM6 = %.2f, p = %.3f)', T.Mean(1),T.Mean(2),T.SEM(1),T.SEM(2), p));
ylim([0 1])
%saveas(gcf,'boxplots01.emf')
