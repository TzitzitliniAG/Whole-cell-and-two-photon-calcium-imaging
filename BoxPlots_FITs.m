%% Tzitzitlini Alejandre ---- last update 2/10/2026
addpath([pwd '\Data\'])
%% GCamp8f
%Dir.A = 'H:\Tzitzi\Pry_analisys\GCamp8f';
%addpath (Dir.A)
cell{1,1} = load('GCamp8mLinearR_4.mat', 'FIT');
%% GCamp8m
%Dir.B = 'H:\Tzitzi\Pry_analisys\GCamp8m';
%addpath (Dir.B)
cell{2,1} = load('GCamp8mLinearR_1.mat', 'FIT');
cell{3,1} = load('GCamp8mLinearR_2.mat', 'FIT');
cell{4,1} = load('GCamp8mLinearR_3.mat', 'FIT');
%% %% GCamp6s tigres
%Dir.C = 'H:\Tzitzi\Pry_analisys\Tigre_Gcamp6s';
%addpath (Dir.C)
cell{5,1} = load('Tigre_GCamp6sLinearR_1.mat', 'FIT');
cell{6,1} = load('Tigre_GCamp6sLinearR_2.mat', 'FIT');
cell{7,1} = load('Tigre_GCamp6sLinearR_3.mat', 'FIT');
%cell{8,1} = load('Tigre_GCamp6sLinearR_4.mat', 'FIT');
%% GCamp6s 
%Dir.D = 'H:\Tzitzi\Pry_analisys\Gcamp6s';
%addpath (Dir.D)
cell{8,1} = load('GCamp6sLinearR_1.mat', 'FIT');
cell{9,1} = load('GCamp6sLinearR_2.mat', 'FIT');
cell{10,1} = load('GCamp6sLinearR_3.mat', 'FIT');
%% DATA FIT linear.rsquare
for i = 1:size(cell,1)
    FIT.burst(i,1) =  cell{i,1}.FIT.burst.gof.linear.rsquare;
    FIT.freq(i,1) =  cell{i,1}.FIT.ins_freq.gof.linear.rsquare;
    FIT.APs(i,1) =  cell{i,1}.FIT.APs.gof.linear.rsquare;
end
%%  PLOT DATA FIT linear.rsquare

figure;
subplot (1,2,1)
boxplot([FIT.burst,FIT.freq,FIT.APs])
hold on 

Gcamp8 = 1:4;
plot (1, FIT.burst(Gcamp8,1),'^','MarkerSize',10,'MarkerEdgeColor','r')   
plot (2, FIT.freq(Gcamp8,1),'^','MarkerSize',10,'MarkerEdgeColor','r')  
plot (3, FIT.APs(Gcamp8,1),'^','MarkerSize',10,'MarkerEdgeColor','r')  

tigre = 5:7;
plot (1, FIT.burst(tigre,1),'square','MarkerSize',10,'MarkerEdgeColor','k')   
plot (2, FIT.freq(tigre,1),'square','MarkerSize',10,'MarkerEdgeColor','k')  
plot (3, FIT.APs(tigre,1),'square','MarkerSize',10,'MarkerEdgeColor','k')  

Gcamp6 = 8:10;
plot (1, FIT.burst(Gcamp6,1),'square','MarkerSize',10,'MarkerEdgeColor','k')   
plot (2, FIT.freq(Gcamp6,1),'square','MarkerSize',10,'MarkerEdgeColor','k')  
plot (3, FIT.APs(Gcamp6,1),'square','MarkerSize',10,'MarkerEdgeColor','k') 

%% DATA mdl.RMSE

for i = 1:size(cell,1)
    MSE.burst(i,1) =  cell{i,1}.FIT.burst.mdl.RMSE;
    MSE.freq(i,1) =  cell{i,1}.FIT.ins_freq.mdl.RMSE;
    MSE.APs(i,1) =  cell{i,1}.FIT.APs.mdl.RMSE;
end
%%  PLOT DATA mdl.RMSE
subplot (1,2,2)

boxplot([MSE.burst,MSE.freq,MSE.APs])
hold on 

Gcamp8 = 1:4;
plot (1, MSE.burst(Gcamp8,1),'^','MarkerSize',10,'MarkerEdgeColor','r')   
plot (2, MSE.freq(Gcamp8,1),'^','MarkerSize',10,'MarkerEdgeColor','r')  
plot (3, MSE.APs(Gcamp8,1),'^','MarkerSize',10,'MarkerEdgeColor','r')  

tigre = 5:7;
plot (1, MSE.burst(tigre,1),'square','MarkerSize',10,'MarkerEdgeColor','k')   
plot (2, MSE.freq(tigre,1),'square','MarkerSize',10,'MarkerEdgeColor','k')  
plot (3, MSE.APs(tigre,1),'square','MarkerSize',10,'MarkerEdgeColor','k')  

Gcamp6 = 8:10;
plot (1, MSE.burst(Gcamp6,1),'square','MarkerSize',10,'MarkerEdgeColor','k')   
plot (2, MSE.freq(Gcamp6,1),'square','MarkerSize',10,'MarkerEdgeColor','k')  
plot (3, MSE.APs(Gcamp6,1),'square','MarkerSize',10,'MarkerEdgeColor','k') 

%% statistics
FIT.data = {FIT.burst,FIT.freq,FIT.APs};
FIT.data_stats = [FIT.burst,FIT.freq,FIT.APs];
FIT.statT = stats_table (FIT.data,2);
disp(FIT.statT)

MSE.data = {MSE.burst,MSE.freq,MSE.APs};
MSE.data_stats = [MSE.burst,MSE.freq,MSE.APs];
MSE.statT = stats_table (MSE.data,2);
disp(MSE.statT)

[FIT.p,FIT.tbl,FIT.stats] = anova1(FIT.data_stats);
[FIT.compare] = multcompare(FIT.stats);
disp(FIT.p)

[MSE.p,MSE.tbl,MSE.stats] = anova1(MSE.data_stats);
[MSE.compare] = multcompare(MSE.stats);
disp(MSE.p)