%% Tzitzitlini Alejandre ---- last update 2/10/2026
%% AWAKE whole cell
Dir.Data = [pwd '\Data_response\'];
addpath (Dir.Data)
addpath([pwd '\Correlation\'])
% primary data
N.nWC8 = 9;
for m = 1:N.nWC8
    fn = sprintf('Awake_CC_GCamp8m_%d', m);
    cell8m{m,1} = load(fn);%, 'FIT','burstAPs','plateau','deltaf_f',Utilities);
    GCamp8.PP_binary{m,1} = cell8m{m,1}.PP_binary;
end
clear fn m
%% IV
%Dir.Data1 = 'H:\Tzitzi\Pry_analisys\GCamp8m';
%addpath (Dir.Data1)
N.nWC8_IV = 3;
for m = 1:N.nWC8_IV
    fn = sprintf('GCamp8m_th_%d', m);
    cell8m{m+N.nWC8,1} = load(fn);
    GCamp8.PP_binary{m+N.nWC8,1} = cell8m{m+N.nWC8,1}.PP_binary;
end
N.nWC8_2 = N.nWC8 + N.nWC8_IV;
%% cell-attached
%%{
%Dir.Data = 'H:\Tzitzi\Pry_analisys\GCamp8m_Awake\Cell-Attached';
%addpath (Dir.Data)
% primary data
N.nCA8 = 6;
for m = 1:N.nCA8
    fn = sprintf('Awake_VC_GCamp8m_%d', m);
    cell8m{m+N.nWC8_2,1} = load(fn);%,'FIT','deltaf_f','patched_cell','burstAPs','plateau','SingleAP');
end 
N.nAll_8 = numel(cell8m);
clear fn m

%% variables
fc = 0.3;
for i = 1:N.nAll_8
GCamp8.binary_signal{i,1} = cell8m{i,1}.Gauss.binary_signal;
GCamp8.time_voltage{i,1} = cell8m{i,1}.Par_VR.time_voltage;
GCamp8.time_transients{i,1} = cell8m{i,1}.Par_Ca.time_transients;
GCamp8.APs_per_frame{i,1} = cell8m{i,1}.Par_VR.APs_per_frame;
GCamp8.Cal_sig{i,1} = smooth(cell8m{i,1}.Cal_sig',20);
%GCamp8.Cal_sig{i,1} = cell8m{i,1}.deltaf_f(cell8m{i,1}.patched_cell,:)';
% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- Plateau --
[PP8_SubD.smoothed{i,1},PP8_SubD.resamp_smooth{i,1},PP8_SubD.resamp_time{i,1},PP8_SubD.resamp_Ca{i,1}]= f_EMA_smooth_2nd( ...
    GCamp8.binary_signal{i,1},GCamp8.Cal_sig{i,1},fc, ...
    GCamp8.time_voltage{i,1},GCamp8.time_transients{i,1});

x = PP8_SubD.resamp_smooth{i,1}(:);
y = PP8_SubD.resamp_Ca{i,1}(:);
PP8_SubD.corr_EMA(i,1) = corr(x,y,'Rows','complete');

% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- APs --
[AP8.smoothed{i,1},AP8.resamp_smooth{i,1},AP8.resamp_time{i,1},AP8.resamp_Ca{i,1}] = f_EMA_smooth_2nd( ...
    GCamp8.APs_per_frame{i,1},GCamp8.Cal_sig{i,1},fc, ...
    GCamp8.time_voltage{i,1},GCamp8.time_transients{i,1});

x = AP8.resamp_smooth{i,1}(:);
AP8.corr_EMA(i,1) = corr(x,y,'Rows','complete');
end

for i = 1:N.nWC8_2
[PP8.smoothed{i,1},PP8.resamp_smooth{i,1},PP8.resamp_time{i,1},PP8.resamp_Ca{i,1}]= f_EMA_smooth_2nd( ...
    GCamp8.PP_binary{i,1},GCamp8.Cal_sig{i,1},fc, ...
    GCamp8.time_voltage{i,1},GCamp8.time_transients{i,1});
x = PP8.resamp_smooth{i,1}(:);
y = PP8.resamp_Ca{i,1}(:);
PP8.corr_EMA(i,1) = corr(x,y,'Rows','complete');
end
%%
figure;
x1 = subplot(3,1,1);
n = 2;
sh = -4;
PP8_SubD.resamp_smooth_shif = circshift(PP8_SubD.resamp_smooth{n,1},sh); % To plot only
PP8.resamp_smooth_shif = circshift(PP8.resamp_smooth{n,1},sh); % To plot only
hold on
plot (PP8_SubD.resamp_time{n,1} ,PP8_SubD.resamp_Ca{n,1})
%plot(Par_VR.time_voltage, Gauss.norm_gauss_platou)
plot (PP8_SubD.resamp_time{n,1} , PP8_SubD.resamp_smooth_shif)
plot (GCamp8.time_voltage{n,1} , GCamp8.binary_signal{n,1}/10, 'g')
plot (GCamp8.time_voltage{n,1} , GCamp8.PP_binary{n,1}/10, 'k')
plot (PP8.resamp_time{n,1},PP8.resamp_smooth_shif,'b')
legend('calcium','Exponential Moving Average plateau')

x2 = subplot(3,1,2);
AP8.resamp_smooth_shif = circshift(AP8.resamp_smooth{n,1} ,sh); % To plot only
plot(AP8.resamp_time{n,1}, AP8.resamp_Ca{n,1} )
hold on
plot(AP8.resamp_time{n,1}, AP8.resamp_smooth_shif*100)
plot(cell8m{n,1}.select_ones(1,:), cell8m{n,1}.select_ones(2,:)-1.1,'|','Markersize',10,'Color','K')
legend('calcium','Exponential Moving Average APs')

x3 = subplot(3,1,3);
plot(cell8m{n,1}.Par_VR.time_voltage, cell8m{n,1}.recording_method,'Color','K')
linkaxes([x1 x2 x3], 'x');
%ylim([-90 30])
%xlim ([234 260])
% saveas(gcf,'traces.emf')
%% GCamp6s
%Dir.Data2 = 'H:\Tzitzi\Pry_analisys\Tigre_Gcamp6s';
%addpath (Dir.Data2)
N.nWC6 = 6;
for m = 1:N.nWC6
    fn = sprintf('Tigre_GCamp6s_th_%d', m);
   cell6s{m,1} = load(fn);%, 'FIT','burstAPs','plateau','deltaf_f',Utilities);
end
clear fn m

%% variables
fc = 0.3;
for i = 1:numel(cell6s) 
GCamp6.PP_binary{i,1} = cell6s{i,1}.PP_binary;
GCamp6.binary_signal{i,1} = cell6s{i,1}.Gauss.binary_signal;
GCamp6.time_voltage{i,1} = cell6s{i,1}.Par_VR.time_voltage;
GCamp6.time_transients{i,1} = cell6s{i,1}.Par_Ca.time_transients;
GCamp6.APs_per_frame{i,1} = cell6s{i,1}.Par_VR.APs_per_frame;
GCamp6.Cal_sig{i,1} = smooth(cell6s{i,1}.Cal_sig',5);

% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- suprathreshold Duration --
[PP6_SubD.smoothed{i,1},PP6_SubD.resamp_smooth{i,1},PP6_SubD.resamp_time{i,1},PP6_SubD.resamp_Ca{i,1}]= f_EMA_smooth_2nd( ...
    GCamp6.binary_signal{i,1},GCamp6.Cal_sig{i,1},fc, ...
    GCamp6.time_voltage{i,1},GCamp6.time_transients{i,1});
x = PP6_SubD.resamp_smooth{i,1}(:);
y = PP6_SubD.resamp_Ca{i,1}(:);
PP6_SubD.corr_EMA(i,1) = corr(x,y,'Rows','complete');
% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- Plateau --

[PP6.smoothed{i,1},PP6.resamp_smooth{i,1},PP6.resamp_time{i,1},PP6.resamp_Ca{i,1}]= f_EMA_smooth_2nd( ...
    GCamp6.PP_binary{i,1},GCamp6.Cal_sig{i,1},fc, ...
    GCamp6.time_voltage{i,1},GCamp6.time_transients{i,1});

x = PP6.resamp_smooth{i,1}(:);
y = PP6.resamp_Ca{i,1}(:);
PP6.corr_EMA(i,1) = corr(x,y,'Rows','complete');

% Exponential Moving Average (EMA) — "One-Sided" Smoothing -- APs --
[AP6.smoothed{i,1},AP6.resamp_smooth{i,1},AP6.resamp_time{i,1},resamp_Ca{i,1}] = f_EMA_smooth_2nd( ...
    GCamp6.APs_per_frame{i,1},GCamp6.Cal_sig{i,1},fc, ...
     GCamp6.time_voltage{i,1},GCamp6.time_transients{i,1});

x = AP6.resamp_smooth{i,1}(:);
AP6.corr_EMA(i,1) = corr(x,y,'Rows','complete');
end

%%
figure
x1 = subplot(2,1,1);
n = 3;
sh = -2;
PP6_SubD.resamp_smooth_shif = circshift(PP6_SubD.resamp_smooth{n,1},sh); % To plot only
PP6.resamp_smooth_shif = circshift(PP6.resamp_smooth{n,1},sh); % To plot only
hold on
plot (PP6_SubD.resamp_time{n,1} ,PP6_SubD.resamp_Ca{n,1} )
plot (PP6_SubD.resamp_time{n,1} , PP6_SubD.resamp_smooth_shif*5)
plot (GCamp6.time_voltage{n,1} , GCamp6.binary_signal{n,1}/10, 'g')
plot (GCamp6.time_voltage{n,1} , GCamp6.PP_binary{n,1}/10, 'k')
plot (PP6.resamp_time{n,1},PP6.resamp_smooth_shif*2,'b')
legend('calcium','Exponential Moving Average plateau')
%-------------------------------------------------------------------------
x2 = subplot(2,1,2);
AP6.resamp_smooth_shif = circshift(AP6.resamp_smooth{n,1} ,sh); % To plot only
plot (AP6.resamp_time{n,1}, resamp_Ca{n,1} )
hold on
plot (AP6.resamp_time{n,1}, AP6.resamp_smooth_shif*100)
plot(cell6s{n,1}.select_ones(1,:), cell6s{n,1}.select_ones(2,:)-1.1,'|','Markersize',10,'Color','K')

legend('calcium','Exponential Moving Average APs')
linkaxes([x1 x2], 'x');
% saveas(gcf,'traces.emf')
%ylim([-0.2 1.1])
%xlim ([165 205])
clear x y x1 x2 n i 

%% Compare calcium correlations with THREE electrophysiology predictors
% Requires structs/vectors:
%   GCaMP8m: PP8_SubD, AP8, PP8
%   GCaMP6s: PP6_SubD, AP6, PP6
% Each input contains one Pearson r per neuron (or a .corr_EMA field).
% Assumption: GCaMP8m whole-cell neurons are FIRST, followed by CA.
% PP8 only contains whole-cell values (or NaNs for all CA neurons).
% GCaMP6s inputs are all whole-cell.
% Requires N.nWC8_2, N.nAll_8, N.nCA8, N.nWC6.
%% 1. Build tables with rows for APs, Plateau, and PPonly
T8 = f_corr_table3(PP8_SubD,AP8,PP8,N.nWC8_2,"G8_","GCaMP8m");
T6 = f_corr_table3(PP6_SubD,AP6,PP6,N.nWC6,"G6_","GCaMP6s");

assert(N.nAll_8==N.nWC8_2+N.nCA8, ...
    'GCaMP8m neuron counts (nAll_8, nWC8_2, nCA8) disagree.');
assert(height(T8)==2*N.nAll_8+N.nWC8_2, ...
    'T8 length differs from expected AP + Plateau + PPonly observations.');
assert(height(T6)==3*N.nWC6, ...
    'GCaMP6s is assumed to contain only whole-cell recordings.');
%% ============================================================
% GCaMP8m whole-cell: Awake vs Anesthetized
% Does recording state affect correlation strength?
% ============================================================
R_G8_state = f_compare_G8m_awake_anesthesia_correlations( ...
    T8, N.nWC8, N.nWC8_IV);

% Results
R_G8_state.contrasts
R_G8_state.interaction_LRT
R_G8_state.sensitivity
R_G8_state.permutation

%% 2. Preserve your ORIGINAL pairwise analyses (AP vs Suprathreshold)
% Filter PPonly out before calling your original two-signal function.
T8_two = f_keepCompleteCells(T8(T8.Signal~='PPonly',:),2);
T6_two = f_keepCompleteCells(T6(T6.Signal~='PPonly',:),2);
T8_two.Signal = removecats(T8_two.Signal);
T6_two.Signal = removecats(T6_two.Signal);

R_recording = f_report_signal_group_LME( ...
    T8_two,'Recording',{'WholeCell','CellAttached'}, ...
    'GCaMP8m: Whole-cell versus cell-attached (AP vs suprathreshold)');

% Ensure globally unique IDs and a common categorical vocabulary.
A = T8_two; B = T6_two;
A.CellID = string(A.CellID); B.CellID = string(B.CellID);
T_two = [A;B];
T_two.CellID = categorical(T_two.CellID);

R_indicator_two = f_report_signal_group_LME( ...
    T_two,'Indicator',{'GCaMP8m','GCaMP6s'}, ...
    'EXPLORATORY: GCaMP8m vs GCaMP6s (all recordings; confounded by type)');

% PREFERRED indicator comparison: restrict BOTH indicators to whole-cell.
% The all-recordings comparison above is not a clean indicator contrast,
% because only GCaMP8m has cell-attached neurons.
T_two_WC = T_two(T_two.Recording=='WholeCell',:);
R_indicator_WC_two = f_report_signal_group_LME( ...
    T_two_WC,'Indicator',{'GCaMP8m','GCaMP6s'}, ...
    'PREFERRED: GCaMP8m vs GCaMP6s (whole-cell, AP vs suprathreshold)');

% Optional common-effect model for the original TWO signals (WC only).
lme_common_two_WC = fitlme(T_two_WC, ...
    'Z ~ Signal + Indicator + (1|CellID)','FitMethod','REML');
fprintf('\nCommon 2-signal WC model (if an additive effect is justified):\n');
disp(lme_common_two_WC.Coefficients)

%% 3. THREE-predictor model: whole-cell neurons ONLY
% Require one finite r for EACH signal in each included neuron.
T8_WC = f_keepCompleteCells(T8(T8.Recording=='WholeCell',:),3);
T6_WC = f_keepCompleteCells(T6(T6.Recording=='WholeCell',:),3);

A = T8_WC; B = T6_WC;
A.CellID = string(A.CellID); B.CellID = string(B.CellID);
T_WC = [A;B];
T_WC.CellID = categorical(T_WC.CellID);

R_three = f_report_three_signal_LME(T_WC);
% R_three.contrasts has within-indicator and between-indicator contrasts:
%   Plateau - APs, PPonly - APs, PPonly - Plateau.
% R_three.interaction_LRT tests whether these signal effects depend
% on GCaMP indicator, using a 2-degree-of-freedom interaction.

%% 4. Plot ALL THREE correlations by recording type and indicator
% Whole-cell: three points per neuron; cell-attached: two points.
% Plot the exact complete-cell cohorts used in the above analyses.
T_CA = T8_two(T8_two.Recording=='CellAttached',:);
A = T_WC; B = T_CA;
A.Signal = string(A.Signal); B.Signal = string(B.Signal);
A.CellID = string(A.CellID); B.CellID = string(B.CellID);
T_plot = [A;B];
T_plot.Signal = categorical(T_plot.Signal,{'APs','Plateau','PPonly'});
T_plot.CellID = categorical(T_plot.CellID);

plotGroups = ["GCaMP8m whole-cell", ...
              "GCaMP8m cell-attached", ...
              "GCaMP6s whole-cell"];
T_plot.PlotGroup = strings(height(T_plot),1);
T_plot.PlotGroup(T_plot.Indicator=='GCaMP8m' & ...
                 T_plot.Recording=='WholeCell') = plotGroups(1);
T_plot.PlotGroup(T_plot.Indicator=='GCaMP8m' & ...
                 T_plot.Recording=='CellAttached') = plotGroups(2);
T_plot.PlotGroup(T_plot.Indicator=='GCaMP6s') = plotGroups(3);

fig = figure('Color','w'); hold on;
colors = lines(3);
markers = {'o','o','^'};
offsets = [-0.12,0,0.12];
legendHandles = gobjects(3,1);
clear colors markers offsets cells_g g fig
for g = 1:3
    cells_g = unique(T_plot.CellID(T_plot.PlotGroup==plotGroups(g)));
    for j = 1:numel(cells_g)
        idx = T_plot.CellID==cells_g(j);
        thisR = T_plot.R(idx);
        thisSignal = string(T_plot.Signal(idx));
        [~,x] = ismember(thisSignal,["APs","Plateau","PPonly"]);
        [x,sortIdx] = sort(x);
        thisR = thisR(sortIdx);
        x = x + offsets(g);
        % RGB-only colors avoid MATLAB versions that reject RGBA lines.
        paleLine = 0.6*[1 1 1] + 0.4*colors(g,:);
        plot(x,thisR,'-','Color',paleLine,'LineWidth',0.9, ...
             'HandleVisibility','off');
        scatter(x,thisR,36,colors(g,:),markers{g},'filled', ...
                'MarkerFaceAlpha',0.7,'HandleVisibility','off');
    end
    legendHandles(g) = scatter(nan,nan,45,colors(g,:), ...
                               markers{g},'filled');
end
xlim([0.65 3.35]);
ylim([0.3 1]);
xticks([1 2 3]);
xticklabels({'AP count','Suprathreshold duration','Smoothed PP only'});
xtickangle(25);
ylabel('Pearson r with calcium signal');
legend(legendHandles,cellstr(plotGroups),'Location','best','Box','off');
box off;
set(fig,'Position',[600 300 400 350]);
% saveas(gcf,'Pearson.emf')
%%
%clear colors markers offsets cells_g g fig x3 x j sh sortIdx thisR thisSignal