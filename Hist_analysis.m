%% Tzitzitlini Alejandre ---- last update 2/10/2026
%% Load_Pry1
Dir.A = 'H:\Tzitzi\Pry_analisys\MatlabCode_pyr\Data';
%Dir.A = 'H:\Tzitzi\Pry_analisys\GCamp8f\1_14Julio2022';
addpath (Dir.A)
Pyr{1,1}= load('GCamp8mLinearR_4'); 
V {1,1} = Pyr{1,1}.Par_VR.Voltage(1227610:end);
%plot(V {1,1})
%% Load_Pry2
%Dir.B = 'H:\Tzitzi\Pry_analisys\Gcamp6s\1_10Marzi2022';
%addpath (Dir.B)
Pyr{2,1}= load('GCamp6sLinearR_1'); 
V {2,1} = Pyr{2,1}.Par_VR.Voltage(1:2268850)*1.2;
%{
time = Pyr{1,1}.Par_VR.time_voltage(1:2268850);
figure; % representative figure
plot(time, V {2,1})
xlim([154 162])
set(gcf,'pos',[1000 500 350 200]) %(X,Y,L,H)
saveas(gcf,'trazo.emf')
%}
%%
%Dir.C = 'H:\Tzitzi\Pry_analisys\Gcamp6s\2_10Febrero2022_IV';
%addpath (Dir.C)
Pyr{3,1}= load('GCamp6sLinearR_2'); 
V {3,1} = Pyr{3,1}.Par_VR.Voltage;
%plot(V {3,1})
%%
%Dir.D = 'H:\Tzitzi\Pry_analisys\Tigre_Gcamp6s\2_13Abril2022';
%addpath (Dir.D)
Pyr{4,1}= load('Tigre_GCamp6sLinearR_2'); 
V{4,1} = Pyr{4,1}.Par_VR.Voltage;
%plot(V {4,1})
%%
%Dir.E = 'H:\Tzitzi\Pry_analisys\Tigre_Gcamp6s\1_13Abril2022';
%addpath (Dir.E)
Pyr{5,1}= load('Tigre_GCamp6sLinearR_1'); 
V{5,1} = Pyr{5,1}.Par_VR.Voltage(1:1952320);
V{5,1} =  detrend(V {5,1})*2.5-65;
%plot(V {5,1})
%% subsaple Voltage data
for i = 1:5
    sub{i,1} =V {i,1}(1:1:end);
end
Bwith = [0.4,0.4,0.4,0.6,0.4]';
%% Count Modes via KDE + findpeaks (Kernel Density Estimation (KDE) )
% 1) Estimate density
for i = 1:5
    [f{i,1}, xi{i,1}] = ksdensity(sub{i,1},'Bandwidth',Bwith(i,1),'NumPoints',10000);
end
pkVals = zeros(5,3);
pkLocs = zeros(5,3);
for i = 1:5
     %2) Find peaks above a prominence threshold
    [pkVals(i,:), pkLocs(i,:)] = findpeaks(f{i,1}, xi{i,1}, ...
        'MinPeakProminence', max(f{i,1})*0.001);
end

figure;
for i = 1:5
plot(pkLocs(i,:),'-')
hold on
end
boxplot(pkLocs(:,:));

%   saveas(gcf,'boxplot.emf')
%T = stats_table (pkLocs,2);
% 3) Plot histogram and fit
i = 4;
figure;
plot(xi{i,1},f{i,1},'LineWidth',1.5); hold on
plot(pkLocs(i,:), pkVals(i,:)+0.02, 'rv','MarkerFaceColor','r');
xlabel('Value'); ylabel('Density');
title(sprintf('Detected %d mode(s)', numel(pkVals(i,:))));
% 3) hist data
edges = linspace(min(sub{i,1}), max(sub{i,1}), 500);
[counts, centers] = histcounts(sub{i,1}, edges, 'Normalization','pdf');
centers = centers(1,1:end-1);
hold on
bar(centers, counts, 1, 'FaceAlpha',0.3); hold on

xlabel('Voltage')
ylabel('Probability Density')
legend('Data hist')
%% ZOOM of 3) Plot histogram and fit
figure;
plot(xi{i,1},f{i,1},'LineWidth',1.5); hold on
plot(pkLocs(i,:), pkVals(i,:)+0.02, 'rv','MarkerFaceColor','r');
xlabel('Value'); ylabel('Density');
title(sprintf('Detected %d mode(s)', numel(pkVals(i,:))));
% 3) hist data
edges = linspace(min(sub{i,1}), max(sub{i,1}), 500);
[counts, centers] = histcounts(sub{i,1}, edges, 'Normalization','pdf');
centers = centers(1,1:end-1);
hold on
bar(centers, counts, 1, 'FaceAlpha',0.3); hold on
xlim([-30 -5])
ylim([0 0.005])
xlabel('Voltage')
ylabel('Probability Density')
legend('Data hist')
%   saveas(gcf,'hist.emf')
%% Gaussian Mixture Model Selection (Parametric)
%Fit GMMs with different numbers of components (e.g. k=1:6) using fitgmdist.
%Compare their Bayesian Information Criterion (BIC).
%The value of _k_ that minimizes BIC is your best guess for the number of modes.
%Pros: Directly yields both the number of modes and their parameters.
%Cons: Assumes Gaussian shape; EM can be slow on huge datasets (use subsampling).
opts = statset('MaxIter',1000,'TolFun',1e-6);
figure;
for i = 1:5
    for k = 1:6
        GM = fitgmdist(sub{i,1}, k, ...
            'Options', opts, ...
            'RegularizationValue',1e-6, ...
            'Replicates',3);
        bic(i,k) = GM.BIC;
    end
end
    %[~, bestK] = min(bic);
    %fprintf('Best‐fit #components (modes) = %d\n', bestK);
figure;
for i = 1 % 1:5
    plot(1:6, bic(i,:),'-o');
    hold on
    xlabel('Number of components'); ylabel('BIC'); 
end
xlim([0.5 6.5])
%   saveas(gcf,'BIC.emf')
%%  Hartigan's Dip Test
[pValue, dip] =HartigansDipTest(sub{i,1});
fprintf('Dip = %.4f, p = %.3f\n', dip, pValue);
if pValue < 0.05
    disp('Reject unimodality (multimodal) at α=0.05');
else
    disp('Cannot reject unimodality');
end
