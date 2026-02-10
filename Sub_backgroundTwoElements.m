function Ca_raster_norm = Sub_backgroundTwoElements (CaTransients,mov_frames)   
%Ca_raster = Ca_raster(Data.similarity.hc_params_PA_raster.dend_order,:);
num_Cells = size(CaTransients,1);
TotalFrames = size(CaTransients,2);
baseline = zeros(num_Cells,1);
prc_thresh = zeros(num_Cells,1);
limit_C1 = 1;%mov_frames+1; 1
limit_C2 = mov_frames; %size(neuronalactivity,1); mov_frames
limit_E1 = mov_frames+1;
limit_E2 = TotalFrames; %size(neuronalactivity,1); mov_frames

            % Raster 1
% Smooth
smooth_value = 1;
for i = 1: num_Cells
    CaTransients_Ctr (i,:) = smooth(CaTransients(i,limit_C1:limit_C2),smooth_value);
end

for n_cell = 1:num_Cells
    prc_thresh(n_cell) = prctile(CaTransients_Ctr(n_cell,:),40);
    baseline(n_cell) = mean(CaTransients_Ctr(n_cell,CaTransients_Ctr(n_cell,:) < prc_thresh(n_cell,:)));
end

Ca_raster_C = CaTransients_Ctr - baseline;

            % Raster 2

for i = 1: num_Cells
    CaTransients_Estim (i,:) = smooth(CaTransients(i,limit_E1:limit_E2),smooth_value);
end

for n_cell = 1:num_Cells
    prc_thresh = prctile(CaTransients_Estim(n_cell,:),60);
    baseline(n_cell) = mean(CaTransients_Estim(n_cell,CaTransients_Estim(n_cell,:) < prc_thresh));
end

Ca_raster_E = CaTransients_Estim - baseline;

Ca_raster_norm = [Ca_raster_C Ca_raster_E];
end