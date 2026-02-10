Dir.A = 'H:\Tzitzi\Pry_analisys\GCamp8f';
addpath (Dir.A)
FIT{1,1} = load('GCamp8fLinearR_1.mat', 'FIT');
plateau{1,1} = load('GCamp8fLinearR_1.mat', 'plateau');

%% GCamp8m
Dir.B = 'H:\Tzitzi\Pry_analisys\GCamp8m';
addpath (Dir.B)
FIT{2,1} = load('GCamp8mLinearR_1.mat', 'FIT');
FIT{3,1} = load('GCamp8mLinearR_2.mat', 'FIT');
FIT{4,1} = load('GCamp8mLinearR_3.mat', 'FIT');
plateau{2,1} = load('GCamp8mLinearR_1.mat', 'plateau');
plateau{3,1} = load('GCamp8mLinearR_2.mat', 'plateau');
plateau{4,1} = load('GCamp8mLinearR_3.mat', 'plateau');
%% %% GCamp6s tigres
Dir.C = 'H:\Tzitzi\Pry_analisys\Tigre_Gcamp6s';
addpath (Dir.C)
FIT{5,1} = load('Tigre_GCamp6sLinearR_1.mat', 'FIT');
FIT{6,1} = load('Tigre_GCamp6sLinearR_2.mat', 'FIT');
FIT{7,1} = load('Tigre_GCamp6sLinearR_3.mat', 'FIT');
plateau{5,1} = load('Tigre_GCamp6sLinearR_1.mat', 'plateau');
plateau{6,1} = load('Tigre_GCamp6sLinearR_2.mat', 'plateau');
plateau{7,1} = load('Tigre_GCamp6sLinearR_3.mat', 'plateau');
%cell{8,1} = load('Tigre_GCamp6sLinearR_4.mat', 'FIT');
%% GCamp6s 
Dir.D = 'H:\Tzitzi\Pry_analisys\Gcamp6s';
addpath (Dir.D)
FIT{8,1} = load('GCamp6sLinearR_1.mat', 'FIT');
FIT{9,1} = load('GCamp6sLinearR_2.mat', 'FIT');
%FIT{10,1} = load('GCamp6sLinearR_3.mat', 'FIT');
plateau{8,1} = load('GCamp6sLinearR_1.mat', 'plateau');
plateau{9,1} = load('GCamp6sLinearR_2.mat', 'plateau');
%plateau{10,1} = load('GCamp6sLinearR_3.mat', 'plateau');
%%

sz = 200;
for i=1:9
%variables
APs{i,1}.x = FIT{i,1}.FIT.APs.x;
APs{i,1}.yCalc1 = FIT{i,1}.FIT.APs.yCalc1;
APs{i,1}.y = FIT{i,1}.FIT.APs.y;
APs_Rsq_all(i,1) = FIT{i,1}.FIT.APs.Rsq_all;

figure;
plot(APs{i,1}.x,APs{i,1}.yCalc1,'-')
hold on
scatter(APs{i,1}.x,APs{i,1}.y,sz,'MarkerEdgeColor','K')

%variables
plateau{i,1}.single = plateau{i,1}.plateau.single;
plateau{i,1}.inburst = plateau{i,1}.plateau.inburst;
% Delete plateaus rows
APs{i,1}.x( plateau{i,1}.single, :) = 0;
APs{i,1}.x( plateau{i,1}.inburst, :) = 0;

APs{i,1}.y( plateau{i,1}.single, :) = 0;
APs{i,1}.y( plateau{i,1}.inburst, :) = 0;
end

% New FIT
%{
APs{1,1}.x([5,6,12,13,15,16], :) = [];
APs{1,1}.y([5,6,12,13,15,16], :) = [];
APs{3,1}.x([26], :) = [];
APs{3,1}.y([26], :) = [];
APs{4,1}.x([59 72], :) = [];
APs{4,1}.y([59 72], :) = [];
APs{5,1}.x([59, 37,39], :) = [];
APs{5,1}.y([59, 37,39], :) = [];
APs{6,1}.x([12], :) = [];
APs{6,1}.y([12], :) = [];
%}
for i=1:9
mask = all(APs{i,1}.x ~= 0, 2) & all(APs{i,1}.y ~= 0, 2);
APs2{i,1}.x = APs{i,1}.x(mask, :);
APs2{i,1}.y = APs{i,1}.y(mask, :);

[APs2{i,1}.fits,APs2{i,1}.gof,APs2{i,1}.mdl,APs2{i,1}.yCalc1,APs2{i,1}.Rsq] = f_linear_regression (APs2{i,1}.x,APs2{i,1}.y);

figure;
plot(APs2{i,1}.x,APs2{i,1}.yCalc1,'-')
hold on
scatter(APs2{i,1}.x,APs2{i,1}.y,sz,'MarkerEdgeColor','K')
xlim([0 max(APs2{i,1}.x)+1])
end


%   DATA Predict amplitude from slope
figure; 
for i=1:4
%avg_FIT(i,1) = APs2{i,1}.Rsq;
avg_slope(i,1) = APs2{i,1}.mdl.Coefficients.Estimate(2);
max_APs_num (i,1) = max(APs2{i,1}.x);
mdl = fitlm(APs2{i,1}.x, APs2{i,1}.y); 
x0 = 1;
x3 = 8;
y1(i,1) = predict(mdl, x0); 
y3(i,1) = predict(mdl, x3);  
plot([y1(i,1) y3(i,1)],'^-','MarkerSize',10,'MarkerEdgeColor','r','Color','r')
hold on
end

for i=5:9
%avg_FIT(i,1) = APs2{i,1}.Rsq;
avg_slope(i,1) = APs2{i,1}.mdl.Coefficients.Estimate(2);
max_APs_num (i,1) = max(APs2{i,1}.x);
mdl = fitlm(APs2{i,1}.x, APs2{i,1}.y); 
x0 = 1;
x3 = 8;
y1(i,1) = predict(mdl, x0); 
y3(i,1) = predict(mdl, x3);  
plot([y1(i,1) y3(i,1)],'square-','MarkerSize',10,'MarkerEdgeColor','k','Color','k')
hold on
end
%ylim([-0.05 0.3])
xlim([0 3])

data_predict = {y1 y3};
T_predict = stats_table (data_predict,1);
%% Slope
figure; 
for i=1:4
    avg_slope(i,1) = APs2{i,1}.mdl.Coefficients.Estimate(2);
    plot(avg_slope(i,1),'^-','MarkerSize',10,'MarkerEdgeColor','r','Color','r')
hold on

end
for i=5:9
    avg_slope(i,1) = APs2{i,1}.mdl.Coefficients.Estimate(2);
    plot(avg_slope(i,1),'square-','MarkerSize',10,'MarkerEdgeColor','k','Color','k')
    hold on
end
ylim([0.001 0.028])
%%

for i=1:9
%variables
%Burst{i,1}.x = FIT{i,1}.FIT.burst.x;
%Burst{i,1}.yCalc1 = FIT{i,1}.FIT.burst.yCalc1;
%Burst{i,1}.y = FIT{i,1}.FIT.burst.y;
avg_slope_burst(i,1) = FIT{i,1}.FIT.APs.mdl.Coefficients.Estimate(2);
%figure;
%plot(Burst{i,1}.x,Burst{i,1}.yCalc1,'-')
%hold on
%scatter(Burst{i,1}.x,Burst{i,1}.y,sz,'MarkerEdgeColor','K')
plot([avg_slope_burst(i,1), avg_slope(i,1)])
hold on
end
xlim([0 3])
%% r square
figure; 
for i=1:4
    APs2_Rsq_all(i,1) = APs2{i,1}.Rsq;
    plot([APs_Rsq_all(i,1),APs2_Rsq_all(i,1)],'^-','MarkerSize',10,'MarkerEdgeColor','r','Color','r')
    hold on
end

for i=5:9
    APs2_Rsq_all(i,1) = APs2{i,1}.Rsq;
    plot([APs_Rsq_all(i,1),APs2_Rsq_all(i,1)],'square-','MarkerSize',10,'MarkerEdgeColor','k','Color','k')
    hold on
end
boxplot([APs_Rsq_all,APs2_Rsq_all])
xlim([0 3])
ylim([-0.1 1])

% saveas(gcf,'fitAPs.emf')
ApsData = [APs_Rsq_all,APs2_Rsq_all]
T_APsfit = stats_table (ApsData,1);

[h,p_APs] = ttest(APs_Rsq_all,APs2_Rsq_all)

T = stats_table ([max_APs_num,max_APs_num],1);