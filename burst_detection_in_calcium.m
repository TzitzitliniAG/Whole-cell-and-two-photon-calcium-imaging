%% Tzitzitlini Alejandre ---- last update 2/10/2026
% load(control_data.mat)
clear all
%dir.savedir = 'H:\Tzitzi\Pry_analisys\GCamp8f\1_14Julio2022';
%dir.data2 = 'GCamp8fLinearR_1';
addpath([pwd '\data_pyr\'])
load('GCamp8mLinearR_4.mat')

%%
addpath([pwd '\Read_Voltage\'])
burst.threshold = 2.5;
idx = Par_VR.inst_freq < burst.threshold;

burst.speaktime_idx = Par_VR.spike_time(idx);
burst.times = burst.speaktime_idx/10000;
%burst.time_ones = ones(size(burst.times,2));
%plot(burst.times,burst.time_ones/2,'o')

burst.speaktime_idx2 = burst.speaktime_idx-10;
%{
figure;
plot (Gauss.binary_signal)
hold on
plot(burst.speaktime_idx2,burst.time_ones/2,'o')
%}
%%
[burst.col_start,burst.col_end,burst.select_singleAP,burst.seconds] = f_detect_APsbrust (burst.speaktime_idx2,Gauss.binary_signal,Par_VR.time_voltage,Par_VR.FPS_V,Par_Ca.time_transients);

%min_Ca = min(Cell_caTransient);
Cal_sig  = Cell_caTransient;
%Cal_sig  = rescale(Cell_caTransient, -0.08, 1);
shiftCa_sig = circshift(Cal_sig,-6); % Gcamp6=-8; Gcamp8=-4

for i = 1:size(burst.col_end,2)
Ca_sig_per_burst.max (i,:) = max(shiftCa_sig(1,burst.col_start(i):burst.col_end(i)));
Ca_sig_per_burst.time (i,:) = Par_Ca.time_transients(1,burst.col_start(i));
Ca_sig_per_burst.min (i,:) = min(Cal_sig(burst.col_start(i):burst.col_start(i)));
end

%f1 = figure;
f1 = subplot(2,1,1);
plot (Par_VR.time_voltage,Gauss.binary_signal/2)
hold on
%plot (Par_Ca.time_transients, shiftCa_sig)
plot (Par_Ca.time_transients, Cal_sig)
%plot(burst_times,burst_time_ones/2,'o')
plot(Ca_sig_per_burst.time,Ca_sig_per_burst.max,'o')
plot(Ca_sig_per_burst.time,Ca_sig_per_burst.min,'o')
plotLine(Par_VR.time_voltage,recording_method/100,[0.3 0.3 0.3])
for i = 1:length(Ca_sig_per_burst.time)
    text(Ca_sig_per_burst.time(i), Ca_sig_per_burst.max(i), num2str(i), 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right')
    text(Ca_sig_per_burst.time(i), Ca_sig_per_burst.min(i), num2str(i), 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right')
end

fig1 = sprintf('%s_signal.fig',dir.fname); saveas(f1,[dir.path,'\' fig1])
%plot(Par_VR.spike_time / Par_VR.FPS_V,Par_VR.inst_freq,'.')

%%   Delete transients when baseline is bigger that 0.2
Filter.Ca_amp_per_burst = Ca_sig_per_burst.max - Ca_sig_per_burst.min;
Filter.Burst_seconds = burst.seconds;
Filter.SingleAP = burst.select_singleAP;
Filter.per_burst_time = Ca_sig_per_burst.time;
Filter.min = Ca_sig_per_burst.min;
Filter.max = Ca_sig_per_burst.max;

Filter.threshold = 0.2;
Filter.delete_cells = Ca_sig_per_burst.min > Filter.threshold;
Filter.rows = find(Filter.delete_cells == 1);

Filter.Ca_amp_per_burst(Filter.rows, :) = [];
Filter.Burst_seconds(Filter.rows, :) = [];
Filter.SingleAP(Filter.rows, :) = [];
Filter.min (Filter.rows, :)= [];
Filter.max (Filter.rows, :)= [];
Filter.per_burst_time (Filter.rows, :)= [];

f2 = subplot(2,1,2);
plot (Par_VR.time_voltage,Gauss.binary_signal/2)
hold on
%plot (Par_Ca.time_transients, shiftCa_sig)
plot (Par_Ca.time_transients, Cal_sig)
%plot(burst_times,burst_time_ones/2,'o')
plot(Filter.per_burst_time,Filter.max,'o')
plot(Filter.per_burst_time,Filter.min,'o')
plotLine(Par_VR.time_voltage,recording_method/100,[0.3 0.3 0.3])
for i = 1:length(Filter.per_burst_time)
    text(Filter.per_burst_time(i), Filter.max(i), num2str(i), 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right')
    text(Filter.per_burst_time(i), Filter.min(i), num2str(i), 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right')
end
linkaxes([f1 f2],'x')
%%   Select single APs 
burst.new_burst_num = size(Filter.SingleAP,1);
for i = 1:burst.new_burst_num-1
    if Filter.SingleAP(i,:) == 1
    burst.singleAPs(i,:) = Filter.Ca_amp_per_burst(i,:);
    burst.time_singleAPs(i,:) = Filter.Burst_seconds(i,:);
    end
end
burst.singleAPs(burst.singleAPs == 0) = [];
burst.time_singleAPs(burst.time_singleAPs == 0) = [];

%% Select busrst

%plateau.single = [3  4	5	8	11	26	31	32	33	34	37	43	44	45	48	50	61	71	72	75];   %   manual selection plateau 
%plateau.inburst = [6  12	13	15	16	23	27	30	38	39	46	47	49	52	54	55	56	59	60	64	66	67	68	69	77	78	79];

%excluded.plateau_single = [35 40 49 53 81 82 104 109];   %   manual selection plateau 
%excluded.plateau_inburst = [43 83 98 140 141];
%excluded.APs_single = [36 44 133 152];   %   manual selection plateau 
%excluded.APs_inburst = [37 41 54 57 74 80 84 96 97 99 100 101 102 103 108 118 132 142 143 144 151];


for i = 1:size(plateau.single,2)
    plateau.time(i,:) = Filter.Burst_seconds(plateau.single(i));
    plateau.amp(i,:) = Filter.Ca_amp_per_burst(plateau.single(i));  
end
for i = 1:size(plateau.inburst,2)
    plateau.inburs_time(i,:) = Filter.Burst_seconds(plateau.inburst(i));
    plateau.inburst_amp(i,:) = Filter.Ca_amp_per_burst(plateau.inburst(i));  
end
%% Linnear regression BURST plateau
lim1 = 1;
lim2 = size (Filter.Burst_seconds,1);

FIT.burst.x = Filter.Burst_seconds(lim1:lim2);
FIT.burst.y = Filter.Ca_amp_per_burst(lim1:lim2);

[FIT.burst.fits,FIT.burst.gof,FIT.burst.mdl,FIT.burst.yCalc1,FIT.burst.Rsq_all] = f_linear_regression (FIT.burst.x,FIT.burst.y);
disp(FIT.burst.mdl.Coefficients)
sz = 200;

f2 = figure;
plot(FIT.burst.x,FIT.burst.yCalc1,'-')
hold on
scatter(FIT.burst.x,FIT.burst.y,sz,'MarkerEdgeColor','K')
scatter(burst.time_singleAPs,burst.singleAPs,sz,'r','x')
scatter(plateau.inburs_time,plateau.inburst_amp,sz,'MarkerEdgeColor','b')
scatter(plateau.time,plateau.amp,sz,'g','x')
title('BURST Linear Regression')
%xlim([-20 800])
%ylim([-0.2 1.1])
%figure;
%gscatter(x,zeros(size(x)),idx,'rb','ox');

%fig2 = sprintf('%s_Burst_LR.fig',dir.fname); saveas(f2,[dir.path,'\' fig2])

fprintf('Linear R²: %.4f\n', FIT.burst.gof.linear.rsquare);
fprintf('Quadratic R²: %.4f\n', FIT.burst.gof.quadratic.rsquare);
fprintf('Exponential R²: %.4f\n', FIT.burst.gof.expon.rsquare);

%% Linear regretion APs number

[APs_number,avg_freq] = f_detect_APsNumber (burst.speaktime_idx2,Par_VR.APs_per_frame,Par_VR.inst_freq,Par_VR.time_voltage);  
APs_number(Filter.rows, :) = [];
avg_freq(Filter.rows, :) = [];

FIT.APs.x = APs_number(lim1:lim2);
FIT.APs.y = Filter.Ca_amp_per_burst(lim1:lim2);

[FIT.APs.fits,FIT.APs.gof,FIT.APs.mdl,FIT.APs.yCalc1,FIT.APs.Rsq_all] = f_linear_regression (FIT.APs.x,FIT.APs.y);
disp(FIT.APs.mdl.Coefficients)

f3 = figure;
plot(FIT.APs.x,FIT.APs.yCalc1,'-')
hold on
scatter(FIT.APs.x,FIT.APs.y,sz,'MarkerEdgeColor','r')
% xlim([0 8])
title('APs# Linear Regression')
%fig3 = sprintf('%s_APs_number_LR.fig',dir.fname); saveas(f3,[dir.path,'\' fig3])

fprintf('Linear R²: %.4f\n', FIT.APs.gof.linear.rsquare);
fprintf('Quadratic R²: %.4f\n', FIT.APs.gof.quadratic.rsquare);
fprintf('Exponential R²: %.4f\n', FIT.APs.gof.expon.rsquare);
%%  Linear regretion frequency number
[FIT.ins_freq.x,FIT.ins_freq.y] = clean_nan (avg_freq,Filter.Ca_amp_per_burst);

[FIT.ins_freq.fits,FIT.ins_freq.gof,FIT.ins_freq.mdl,FIT.ins_freq.yCalc1,FIT.ins_freq.Rsq_all] = f_linear_regression (FIT.ins_freq.x,FIT.ins_freq.y);
disp(FIT.ins_freq.mdl.Coefficients)

figure;
plot(FIT.ins_freq.x,FIT.ins_freq.yCalc1,'-')
hold on
scatter(FIT.ins_freq.x,FIT.ins_freq.y,sz,'MarkerEdgeColor','K')
title('Avg Frequency Linear Regression')
%fig4 = sprintf('%s_AvgFreg_LR.fig',dir.fname); saveas(f4,[dir.path,'\' fig4])

fprintf('Linear R²: %.4f\n', FIT.ins_freq.gof.linear.rsquare);
fprintf('Quadratic R²: %.4f\n', FIT.ins_freq.gof.quadratic.rsquare);
fprintf('Exponential R²: %.4f\n', FIT.ins_freq.gof.expon.rsquare);
%%
clear f1 f2 f3 f4 fig1 fig2 fig3 fig4 i

%save([dir.savedir, '\' dir.data2]);

%clear all
