%% Tzitzitlini Alejandre ---- last update 2/10/2026
%pathtool
% Path is the directory with all the files
addpath([pwd '\data_pyr\'])
%dir.path = 'H:\Tzitzi\Pry_analisys\GCamp8\1_14Julio2022\Data_pyr';
%path = uigetdir(); % if you want to select your own forlder
%addpath(dir.path)
dir.fname = 'control';
%% 1. Read video, voltagerecording and neuronal activity

addpath([pwd '\Read_data\'])

    % Read Video
Par_Ca.movie_name ='NoVstim-003_MOCO';
utilities.xml = "NoVstim-003.xml";
%[~,Par_Ca.prop] = Read_Tiff_File('NoVstim-003_MOCO.tif');
Par_Ca.mov_frames = 5655; %Par_Ca.prop.frames;

    % Read Voltage Recording
Par_VR.VoltageRecording = ('VoltageRecording_001.csv');
Par_VR.VR  = readtable(Par_VR.VoltageRecording);
    %Read Calcium transients
Par_Ca.CaTransients = ('Results.csv');
Par_Ca.neuronalactivity  = readtable(Par_Ca.CaTransients);

Par_Ca.limit1 = 1; %mov_frames+1; 1
Par_Ca.limit2 = Par_Ca.mov_frames; %size(neuronalactivity,1); mov_frames

%red_rois = [1 67];
%utilities.BG_table = ('Background.csv');
%utilities.background  = readtable(utilities.BG_table);

Par_Vstim.VisualStim = 'natural_images';   %'gradings', 'natural_images'
utilities.OverlayElements = ('OverlayElements.csv');
utilities.coordinates_prop = Read_XY_file(utilities.OverlayElements);

utilities.opts = xmlImportOptions("VariableSelectors","//@relativeTime");
utilities.FRT = readtable(utilities.xml, utilities.opts);
Par_Ca.frame_relativeTime = str2double(utilities.FRT.Var1(end)); % movie frame relative time

utilities.opts = xmlImportOptions("VariableSelectors","//@value");
utilities.FP = readtable(utilities.xml, utilities.opts);
Par_Ca.frame_period  = str2double(utilities.FP.Var1(end-3)); % movie frame period 

Par_VR.FPS_V = 10000; % Adquisition frequency, Voltage Recording 10 khz

patched_cell = 1; % Patched cell

%% 2. VARIABLES
    % Video frames
%Par_Ca.transients = Substrac_background (Par_Ca.neuronalactivity,utilities.background); %with background
utilities.size_neuroactivity = size (Par_Ca.neuronalactivity,2);
Par_Ca.transients  =  Par_Ca.neuronalactivity{1:end,2:utilities.size_neuroactivity}; %without background
Par_Ca.CaTransients = Par_Ca.transients(:,:)';

%Cell_caTransient = CaTransients (patched_cell,:);
Par_Ca.length_transients = 1:length(Par_Ca.transients(Par_Ca.limit1:Par_Ca.limit2,1));
Par_Ca.time_transients = (Par_Ca.length_transients* (Par_Ca.frame_period*2)); 
%Par_Ca.time_transients = (Par_Ca.length_transients* Par_Ca.frame_period/2); 

utilities.ROIs = utilities.coordinates_prop.XY;
%% 3. Read Calcium transients, Neuronal activity

num_cells = size(Par_Ca.CaTransients,1);
utilities.baseline = zeros(num_cells,1);

for n_cell = 1:num_cells
    utilities.prc_thresh = prctile(Par_Ca.CaTransients(n_cell,:),60);
    utilities.baseline(n_cell) = mean(Par_Ca.CaTransients(n_cell,Par_Ca.CaTransients(n_cell,:) < utilities.prc_thresh));
end
Ca_raster = Par_Ca.CaTransients - utilities.baseline;

for cell = 1:num_cells
    utilities.max_val(cell,:) = max(Ca_raster(cell,:));
    Ca_raster_norm(cell,:) = Ca_raster(cell,:)/utilities.max_val(cell,:);
end
deltaf_f = (Par_Ca.CaTransients - utilities.baseline) ./ max(utilities.baseline, eps);

clear cell
%% Figure Calcium Transients Normalized
figure;
plot(Par_Ca.time_transients,Par_Ca.CaTransients(1,:),'LineWidth',1)

%% 4. Voltage recording
    % Read Voltage Recording table
Par_VR.time_voltage = Par_VR.VR.Time_ms_/1000;    % ms to seconds
Par_VR.Voltage = Par_VR.VR.Voltage1*100;
%   Par_VR.Voltage = rescale(Par_VR.Voltage, -70, 10);
Par_VR.Current = Par_VR.VR.Current1*100;
recording_method = Par_VR.Voltage; % Current or Voltage
% recording_method = rescale(recording_method, -70, 10);
%{
%When correcting thebaseline
[recording_method,~] = Remove_Oscillations(recording_method,0.01);
max_V = max(recording_method);
median_V = median(recording_method);
%}
Par_VR.max_V = max(recording_method);
Par_VR.median_V = median(recording_method);
Par_VR.min_V = min(recording_method);
Par_Vstim.Vstim = Par_VR.VR.VisualStim;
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
%%
f2 = figure;
n1 = 4;
    % Figure Calcium Transients Normalized
s4 = subplot (n1,1,4);
imagesc(Par_Ca.time_transients, [], norm)
clim([0 1]) 
    %Figure Inference
s2 = subplot (n1,1,2);
imagesc(Par_Ca.time_transients, [], Par_Ca.raster_inferenceTh)  % (inference method 'derivative')
    %clim([0 1]);
    % Figure Raster binarized
s3 = subplot (n1,1,3);
imagesc(Par_Ca.time_transients, [], Par_Ca.raster_binary) 
    %Figure calcium transiente with Raster binarized from inference
s1= subplot (n1,1,1);
plot(Par_Ca.time_transients, Cell_caTransient*100-80,'LineWidth',1); hold on
    % Plot Voltage Membrane Recording
plotLine(Par_VR.time_voltage,recording_method,[0.3 0.3 0.3])
    % Plot Raster Data from Patched Cell
inference_acivity = [Par_Ca.time_transients; Par_Ca.raster_binary(patched_cell,:)];
select_ones = inference_acivity(:,inference_acivity(2,:) == 1);
plot(select_ones(1,:), select_ones(2,:) * 20 + Par_VR.median_V,'|','Markersize',8)
    % Plot cell Inference
plot(Par_Ca.time_transients, Par_Ca.raster_inferenceTh(patched_cell,:)*800,'LineWidth',1)
xlim ([1 Par_Ca.time_transients(end)])
linkaxes([s1 s2 s3 s4], 'x')
clear s1 s2 s3 s4 inference_acivity select_ones

%fig2 = sprintf('%s_data.fig',dir.fname); saveas(f2,[dir.path,'\' fig2])
%%   Get spikes frequency
addpath([pwd '\Read_Voltage\'])

Par_VR.AP_th = -9; %   floor(std(recording_method)-20);
Par_VR.mode = 'peaks';  %mode = mode to find: 'peaks' or 'valleys'

[Par_VR.inst_freq,Par_VR.spike_time,Par_Ca.time_transientsT,Par_Ca.Aps_in_frames_bins,Par_Ca.AP_inference,Par_VR.frames,Par_VR.Hz] = Get_Voltage_Variables(recording_method, ...
    Par_VR.FPS_V,Par_VR.AP_th,Par_Ca.time_transients,Par_VR.mode);
%%
% recording_method = smooth(recording_method,10);
%%{
Par_VR.smooth_win = 100; %ms 100, 0.034
[Par_VR.APs_gauss,Par_VR.APs_per_frame] = f_smooth_gauss_TA (recording_method,Par_VR.AP_th,Par_VR.mode,Par_VR.FPS_V,Par_VR.smooth_win);

figure; 
utilities.max_rm = max (recording_method);
plot(Par_VR.time_voltage,Par_VR.APs_per_frame+utilities.max_rm)
hold on
plot(Par_VR.time_voltage,recording_method)
plot(Par_VR.time_voltage,Par_VR.APs_gauss+utilities.max_rm)
title('APs gauss')
%%}
% Set your threshold
Gauss.thresh_platou = -30; %  (Par_VR.median_V-Par_VR.max_V)/2
% Binarize: above threshold = 1, below or equal = 0
Gauss.binary_signal = recording_method > Gauss.thresh_platou;

[Gauss.norm_gauss_APs,Gauss.norm_gauss_platou] = f_gaussian_kernel(Gauss.binary_signal,Par_VR.APs_per_frame);

f5 = figure;
s1 = 4;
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

q4= subplot (s1,1,4);
plot(Par_VR.time_voltage,recording_method,'k')
linkaxes([q1 q2 q3 q4], 'x'); legend('voltage')
%fig5 = sprintf('%s_spikes_burst.fig',dir.fname); saveas(f5,[dir.path,'\' fig5])
% xlim([160 200])
% ylim([-85  30])
% saveas(gcf,'signal.emf')

figure;
plot(Par_VR.time_voltage,recording_method,'k')
hold on
plot(Par_VR.spike_time / Par_VR.FPS_V, Par_VR.inst_freq,'o')
plot (Par_Ca.time_transients, Cell_caTransient*100)

%%
f4 = figure;
m1 = 5;
    %   plot voltage membrane, patched neuron and bin APs and inference
p1= subplot (m1,1,1:2);
plot(Par_VR.time_voltage,Par_VR.APs_per_frame+utilities.max_rm)
hold on
plotLine(Par_VR.time_voltage,recording_method,[0.3 0.3 0.3])
plot(Par_VR.time_voltage,Par_VR.APs_gauss+utilities.max_rm)
plot(Par_Ca.time_transients, Cell_caTransient*10+utilities.max_rm, 'LineWidth',1)

p2 = subplot (m1,1,3:4);
imagesc(Par_Ca.time_transientsT, [], Par_Ca.raster_inferenceTh)  % (inference method 'derivative')
%caxis([0 2.5])
%title(['Electrical Recorded Cell = ' num2str(similarity.inference_position)])

legend_text = {};
p3 = subplot (m1,1,5);
if strcmp(Par_Vstim.VisualStim,'natural_images')  %VisualStim == 'natural_images','gradings'
    p3 = subplot (m1,1,5);
    plot(Par_VR.time_voltage,Par_Vstim.Vstim)
elseif strcmp(Par_Vstim.VisualStim,'gradings')
    Par_Vstim.Vstim_Ca_frames = interp1(1:numel(Par_Vstim.Vstim),Par_Vstim.Vstim,linspace(1,numel(Par_Vstim.Vstim),numel(Par_Ca.time_transients)));
    Par_Vstim.stimuli = downsample(round(Par_Vstim.Vstim_Ca_frames*2),round(1/Par_Ca.mov_frames*Par_Ca.mov_frames));
    Par_Vstim.stims = setdiff(unique(Par_Vstim.stimuli),0);
    p3 = subplot (m1,1,5);
    plot(Par_Ca.time_transientsT,Par_Vstim.stimuli)
    Par_Vstim.stim_text = '→↗↑↖←↙↓↘';
    for i = Par_Vstim.stims
        Par_Vstim.stim = Par_Vstim.stimuli==i;
        plot(Par_Ca.time_transientsT,Par_Vstim.stim) %,Get_Color(i),0.8)
        hold on
        legend_text = [legend_text {Par_Vstim.stim_text(i)}];
    end        
        legend(legend_text)
end
xlim ([1 Par_Ca.time_transientsT(end)])

linkaxes([p1 p2 p3], 'x')
xlim ([1 Par_Ca.time_transientsT(end)])

%fig4 = sprintf('%s_inference.fig',dir.fname); saveas(f4,[dir.path,'\' fig4])
%% SAVE DATA
clear f1 f2 f3 f4 f5 fig1 fig2 fig3 fig4 fig5 i p1 p2 p3 legend_text m1 q1 q2 q3 q4 s1 n1

%dir.fname_data = sprintf('%s_data',dir.fname); save([dir.path, '\' dir.fname_data]);
