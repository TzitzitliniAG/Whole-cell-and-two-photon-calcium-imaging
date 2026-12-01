%% Tzitzitlini Alejandre ---- last update 2/10/2026
%pathtool
% Path is the directory with all the files
addpath([pwd '\Data_response\'])
addpath([pwd '\Read_Voltage\'])

%dir.path = 'H:\Tzitzi\Pry_analisys\MatlabCode_pyr_response\Data_response';
%path = uigetdir(); % if you want to select your own forlder
%addpath(dir.path)
dir.fname = 'control4x-002';
%% 1. Read video, voltagerecording and neuronal activity
    % Read Video

Par_Ca.movie_name = dir.fname;
utilities.xml = [dir.fname '.xml'];  % "name.xml";
%[~,Par_Ca.prop] = Read_Tiff_File ([dir.fname '.tif']);    % ('name.tif');
Par_Ca.prop.frames = 9834;
Par_Ca.mov_frames = Par_Ca.prop.frames;

    % Read Voltage Recording
Par_VR.VoltageRecording = [dir.fname '_Cycle00001_VoltageRecording_001.csv']; %('ctr-003_Cycle00001_VoltageRecording_001.csv');
Par_VR.VR  = readtable(Par_VR.VoltageRecording);
    %Read Calcium transients
Par_Ca.CaTransients = ('Results.csv');
Par_Ca.neuronalactivity  = readtable(Par_Ca.CaTransients);

if size(Par_Ca.neuronalactivity,1) == Par_Ca.prop.frames
Par_Ca.limit1 = 1; %mov_frames+1; 1
Par_Ca.mov_frames = Par_Ca.prop.frames;
Par_Ca.limit2 = Par_Ca.mov_frames; %size(neuronalactivity,1); mov_frames
else
Par_Ca.limit1 = 1; %mov_frames+1; 1
Par_Ca.mov_frames = Par_Ca.prop.frames-1;
Par_Ca.limit2 = size(Par_Ca.neuronalactivity,1); %size(neuronalactivity,1); mov_frames
end

%   utilities.BG_table = ('Background.csv');
%   utilities.background  = readtable(utilities.BG_table);

Par_Vstim.VisualStim = 'natural_images';   %'gradings', 'natural_images'
utilities.OverlayElements = ('OverlayElements.csv');
utilities.coordinates_prop = Read_XY_file(utilities.OverlayElements);

utilities.opts = xmlImportOptions("VariableSelectors","//@relativeTime");
utilities.FRT = readtable(utilities.xml, utilities.opts);
Par_Ca.frame_relativeTime = str2double(utilities.FRT.Var1(end)); % movie frame relative time

utilities.opts = xmlImportOptions("VariableSelectors","//@value");
utilities.FP = readtable(utilities.xml, utilities.opts);
Par_Ca.frame_period  = str2double(utilities.FP.Var1(end-3)); % movie frame period 

utilities.ZAxis = f_read_XLM_files (utilities.xml,'ZAxis');
utilities.PowerLaser = f_read_XLM_files (utilities.xml,'laserPower');
utilities.zoom = f_read_XLM_files (utilities.xml,'opticalZoom');

Par_VR.FPS_V = 10000; % Adquisition frequency, Voltage Recording

patched_cell = 1; % Patched cell
%% 2. VARIABLES
    % Video frames
%   Par_Ca.transients = Substrac_background (Par_Ca.neuronalactivity,utilities.background); %with background
utilities.size_neuroactivity = size (Par_Ca.neuronalactivity,2);
Par_Ca.transients  =  Par_Ca.neuronalactivity{Par_Ca.limit1:Par_Ca.limit2,2:utilities.size_neuroactivity}; %without background substraction
Par_Ca.CaTransients = Par_Ca.transients(:,:)';
Par_Ca.length_transients = 1:length(Par_Ca.transients(1:Par_Ca.limit2,1));

Par_Ca.time_transients = (Par_Ca.length_transients*(Par_Ca.frame_period)); 
utilities.ROIs = utilities.coordinates_prop.XY;

%% 3. Read Calcium transients, Neuronal activity
%{
drift_pct  = f_baseline_drift(Calcium_signal, Time);
Par_Ca  = f_baseDriftCorrection(D{i}.Par_Ca.CaTransients(1,:) ...
    ,D{i}.Par_Ca.time_transients(end,:));
Par_Ca.Ca_corrected = Par_Ca;
%}
Par_Ca.Ca_corrected = Par_Ca.CaTransients(:,:);
num_cells = size(Par_Ca.Ca_corrected,1);
utilities.baseline = zeros(num_cells,1);

for n_cell = 1:num_cells
    utilities.prc_thresh = prctile(Par_Ca.Ca_corrected(n_cell,:),30);
    utilities.baseline(n_cell) = mean(Par_Ca.Ca_corrected ...
        (n_cell,Par_Ca.Ca_corrected(n_cell,:) < utilities.prc_thresh));
end
Ca_raster = Par_Ca.Ca_corrected - utilities.baseline;

for cell = 1:num_cells
    utilities.max_val(cell,:) = max(Ca_raster(cell,:));
    Ca_raster_norm(cell,:) = Ca_raster(cell,:)/utilities.max_val(cell,:);
end
deltaf_f = (Par_Ca.Ca_corrected - utilities.baseline) ./ max(utilities.baseline, eps);

%% 4. Voltage recording
    % Read Voltage Recording table

Par_VR.limVR1 = 1;
Par_VR.limVR = size(Par_VR.VR.Time_ms_,1);
%Par_VR.VR = Par_VR.VR(1:size(Par_VR.VR.Time_ms_,1)/2,:);
%Par_VR.limVR = size(Par_VR.VR.Time_ms_,1);
Par_Vstim.Vstim = Par_VR.VR.VisualStim(Par_VR.limVR1:Par_VR.limVR,:);
Par_VR.time_voltage = Par_VR.VR.Time_ms_(Par_VR.limVR1:Par_VR.limVR,:)/1000;   % ms to seconds
Par_VR.Voltage = Par_VR.VR.Voltage1(Par_VR.limVR1:Par_VR.limVR,:)*100; %Par_VR.VR.Voltage1*100;
Par_VR.Current = Par_VR.VR.Current1(Par_VR.limVR1:Par_VR.limVR,:)*100; %Par_VR.VR.Current1*100;
recording_method = Par_VR.Voltage; % Current or Voltage
%{
[recording_method2,~] = Remove_Oscillations(recording_method,0.05);
recording_method = rescale(recording_method2, -70, 20);
%}
Par_VR.max_V = max(recording_method);
Par_VR.median_V = median(recording_method);
Par_VR.mean_V = mean(recording_method);
Par_VR.min_V = min(recording_method);
% (Par_VR.median_V-Par_VR.max_V)/2
%% 5. Get raster
% Get Raster from Calcium Imaging transients (inference method 'derivative')
norm = Ca_raster_norm(:,Par_Ca.limit1:Par_Ca.limit2);
   % Calcium Deconvolution
Par_Ca.method =  'derivative';         %'foopsi' 'oasis' 'derivative'
Par_Ca.th = 2.5;
[Par_Ca.raster_binary,~,Par_Ca.raster_inferenceTh,~,~] = Get_Raster_From_Transients(norm,Par_Ca.th,Par_Ca.method); % Raster Vector
Par_Ca.raster_binaryLogic = logical (Par_Ca.raster_binary); % Raster Logical

% Calcium transcient from Patched Cell
Cell_caTransient = norm (patched_cell,:);
%%   Get spikes frequency
Par_VR.AP_th = -10; %   floor(std(recording_method)-20);
Par_VR.mode = 'peaks';  %mode = mode to find: 'peaks' or 'valleys'

[Par_VR.inst_freq,Par_VR.spike_time,Par_Ca.time_transientsT,Par_Ca.Aps_in_frames_bins,Par_Ca.AP_inference,Par_VR.frames,Par_VR.Hz] = Get_Voltage_Variables(recording_method, ...
    Par_VR.FPS_V,Par_VR.AP_th,Par_Ca.time_transients,Par_VR.mode);
%%
% recording_method = smooth(recording_method,10);

Par_VR.smooth_win = 100; %ms 100, 0.034
[Par_VR.APs_gauss,Par_VR.APs_per_frame] = f_smooth_gauss_TA (recording_method,Par_VR.AP_th,Par_VR.mode,Par_VR.FPS_V,Par_VR.smooth_win);

% Set your threshold
Gauss.thresh_platou = -30; % 
% (Par_VR.median_V-Par_VR.max_V)/2
% Binarize: above threshold = 1, below or equal = 0
Gauss.binary_signal = recording_method > Gauss.thresh_platou;

[Gauss.norm_gauss_APs,Gauss.norm_gauss_platou] = f_gaussian_kernel(Gauss.binary_signal,Par_VR.APs_per_frame);

figure;
s1 = 5;
q1= subplot (s1,1,1);
%plot(Par_VR.spike_time/Par_VR.FPS_V, Par_VR.inst_freq/100)
hold on
%plot(Par_VR.spike_time/Par_VR.FPS_V, Par_VR.inst_freq/100,'o')
inference_acivity = [Par_VR.time_voltage'; Par_VR.APs_per_frame'];
select_ones = inference_acivity(:,inference_acivity(2,:) == 1);
plot(select_ones(1,:), select_ones(2,:),'|','Markersize',20)
plot(Par_VR.time_voltage, Gauss.norm_gauss_APs)
ylim([-0.2  2]); legend('spikes detenction','norm gauss APs')

q2= subplot (s1,1,2);
plot (Par_VR.time_voltage, Gauss.binary_signal)
hold on
plot(Par_VR.time_voltage, Gauss.norm_gauss_platou)
ylim([-0.2  1.2]); legend('gauss platou','norm gauss APs')

q3= subplot (s1,1,3);
plot (Par_Ca.time_transients, Cell_caTransient)
ylim([-0.2  1.2]); legend('calcium sig')
yline(0,'--k');

q4= subplot (s1,1,4);
plot(Par_VR.time_voltage,recording_method,'k'); legend('voltage')
yline(Gauss.thresh_platou,'--k');
yline(Par_VR.AP_th,'--k');

q5= subplot (s1,1,5);
plot(Par_VR.time_voltage,Par_VR.Current,'k'); legend('Current')
linkaxes([q1 q2 q3 q4 q5], 'x'); legend('voltage')
%fig5 = sprintf('%s_spikes_burst.fig',dir.fname); saveas(f5,[dir.path,'\' fig5])
% xlim([160 200])
% xlim([90 130])
% ylim([-100  30])
% saveas(gcf,'signal.emf')

%% SAVE DATA
clear f1 f2 f3 f4 f5 fig1 fig2 fig3 fig4 fig5 i p1 p2 p3 legend_text m1 q1 q2 q3 q4 s1 n1 ans q5
%%
burst.threshold = 2.5;
idx = Par_VR.inst_freq < burst.threshold;
burst.speaktime_idx = Par_VR.spike_time(idx);
burst.times = burst.speaktime_idx/10000;
burst.speaktime_idx2 = burst.speaktime_idx-12; %10% Gcamp6=-12; Gcamp8=-10
%%
[burst.col_start,burst.col_end,burst.select_APs,burst.ms_seconds] = f_detect_APsbrust (burst.speaktime_idx2, ...
    Gauss.binary_signal,Par_VR.time_voltage,Par_VR.FPS_V,Par_Ca.time_transients,Par_VR.APs_per_frame);

Cal_sig  = Ca_raster_norm(patched_cell,:); %Cell_caTransient;
%Cal_sig  = smooth(Cal_sig, 10);
%Cal_sig  = rescale(Ca_raster_norm(patched_cell,:), -0., 1);
shiftCa_sig = circshift(Cal_sig,-4); % Gcamp6=-10; Gcamp8=-4

for i = 1:size(burst.col_end,2)
Ca_sig_per_burst.max (i,:) = max(shiftCa_sig(1,burst.col_start(i):burst.col_end(i)));
Ca_sig_per_burst.time (i,:) = Par_Ca.time_transients(1,burst.col_start(i));
Ca_sig_per_burst.min (i,:) = min(Cal_sig(burst.col_start(i):burst.col_start(i)));
end

figure;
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
%---------------------------------------------------------------------------
%   Delete transients when baseline is bigger that 0.2
Filter.Ca_amp_per_burst = Ca_sig_per_burst.max - Ca_sig_per_burst.min;
Filter.Burst_ms_seconds = burst.ms_seconds;
Filter.SingleAP = burst.select_APs;
Filter.per_burst_time = Ca_sig_per_burst.time;
Filter.min = Ca_sig_per_burst.min;
Filter.max = Ca_sig_per_burst.max;

%Filter.threshold = 0.15 .* max(deltaf_f(patched_cell,:));
Filter.threshold = 0.15;
Filter.delete_cells = Ca_sig_per_burst.min > Filter.threshold;
Filter.rows = find(Filter.delete_cells == 1);

Filter.Ca_amp_per_burst(Filter.rows, :) = [];
Filter.Burst_ms_seconds(Filter.rows, :) = [];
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
%% Select busrst
% Threshold for each observation
threshold = 5 * Filter.SingleAP;
% Logical index
idx = Filter.Burst_ms_seconds < threshold;
rows = (1:numel(Filter.SingleAP))';
% Store the values
burstAPs.rows = rows (idx);
plateau.rows = rows (~idx);
SingleAP.rows = find(Filter.SingleAP == 1);

SingleAP.time = [];
SingleAP.amp  = [];
burstAPs.time = [];
burstAPs.amp  = [];
plateau.time = [];
plateau.amp  = [];

%   single APs
for i = 1:size(SingleAP.rows,1)
    SingleAP.time(i,:) = Filter.Burst_ms_seconds(SingleAP.rows(i));
    SingleAP.amp(i,:) = Filter.Ca_amp_per_burst(SingleAP.rows(i));  
end
%   Burst APs
for i = 1:size(burstAPs.rows,1)
    burstAPs.time(i,:) = Filter.Burst_ms_seconds(burstAPs.rows(i));
    burstAPs.amp(i,:) = Filter.Ca_amp_per_burst(burstAPs.rows(i));  
end
%   Plateaux
for i = 1:size(plateau.rows,1)
    plateau.time(i,:) = Filter.Burst_ms_seconds(plateau.rows(i));
    plateau.amp(i,:) = Filter.Ca_amp_per_burst(plateau.rows(i));  
end

% ----------------- Linnear regression BURST plateau ----------------
lim1 = 1;
lim2 = size (Filter.Burst_ms_seconds,1);

FIT.burst.x = Filter.Burst_ms_seconds(lim1:lim2);
FIT.burst.y = Filter.Ca_amp_per_burst(lim1:lim2);

[FIT.burst.fits,FIT.burst.gof,FIT.burst.mdl,...
    FIT.burst.Rsq_all] = f_linear_regression (FIT.burst.x,FIT.burst.y);
disp(FIT.burst.mdl.Coefficients)
sz = 100;


fprintf('Linear R²: %.4f\n', FIT.burst.gof.linear.rsquare);
fprintf('Quadratic R²: %.4f\n', FIT.burst.gof.quadratic.rsquare);
fprintf('Exponential R²: %.4f\n', FIT.burst.gof.expon.rsquare);

%--------------------------- Linear regretion APsnumber---------------------

[APs_number,avg_freq] = f_detect_APsNumber (burst.speaktime_idx2,Par_VR.APs_per_frame,Par_VR.inst_freq,Par_VR.time_voltage);  
APs_number(Filter.rows, :) = [];
avg_freq(Filter.rows, :) = [];

FIT.APs.x = APs_number(lim1:lim2);
FIT.APs.y = Filter.Ca_amp_per_burst(lim1:lim2);

[FIT.APs.fits,FIT.APs.gof,FIT.APs.mdl,...
    FIT.APs.Rsq_all] = f_linear_regression (FIT.APs.x,FIT.APs.y);
disp(FIT.APs.mdl.Coefficients)


fprintf('Linear R²: %.4f\n', FIT.APs.gof.linear.rsquare);
fprintf('Quadratic R²: %.4f\n', FIT.APs.gof.quadratic.rsquare);
fprintf('Exponential R²: %.4f\n', FIT.APs.gof.expon.rsquare);
% -------------- Linear regretion frequency number-------------------------
[FIT.freq.x,FIT.freq.y] = clean_nan (avg_freq,Filter.Ca_amp_per_burst(lim1:lim2));

[FIT.freq.fits,FIT.freq.gof,FIT.freq.mdl,...
    FIT.freq.Rsq_all] = f_linear_regression (FIT.freq.x,FIT.freq.y);

disp(FIT.freq.mdl.Coefficients)

fprintf('Linear R²: %.4f\n', FIT.freq.gof.linear.rsquare);
fprintf('Quadratic R²: %.4f\n', FIT.freq.gof.quadratic.rsquare);
fprintf('Exponential R²: %.4f\n', FIT.freq.gof.expon.rsquare);

%% SMOOTHS PP
    % Smooth PP singnal only ---------------------------------------------
%recording_method = rescale(recording_method, -80, 30);
PP_threshold = -35; %25
PP_binary = f_binary_PP(recording_method,Par_VR.spike_time,PP_threshold);
%% Spike detection -- Derivative method --
Par_VR.dVdt_th = 25;    % mV/ms

[Par_VR.spike_time_dVdt, Par_VR.APs_per_frame_dVdt, ...
    Par_VR.APs_gauss_dVdt, Par_VR.spike_onset_dVdt, ...
    Par_VR.dVdt, Par_VR.isi_dVdt,Par_VR.Freq_dVdt,Par_VR.st_dVdt] =  f_spikes_dVdt_TA(...
    recording_method,Par_VR.dVdt_th, Par_VR.FPS_V, Par_VR.smooth_win);
Par_VR.APs_per_frame_dVdt = logical(Par_VR.APs_per_frame_dVdt);

spikeD = f_spike_comparison (Par_VR);

clear f1 f2 f3 f4 fig1 fig2 fig3 i F1 f5 fig4
%%
%{
dir.data = 'Awake_CC_GCamp8m_1';
dir.savedir = [pwd '\Data_response\'];
save([dir.savedir, '\' dir.data]);

%}
close all
clear all