function [inst_freq,spike_time,time_transientsT,Aps_in_frames_bins,PA_inference,frames,Hz] = Get_Voltage_Variables(Voltage,FPS_V,AP_th,time_transients,mode)
%[inst_freq,spike_time,time_transientsT,Aps_in_frames_bins,PA_inference] = Get_Voltage_Variables(Voltage,FPS_V,AP_th,time_transients,mode)
%[inst_freq,spike_time,time_transientsT,Aps_in_frames_bins,PA_inference,frames,Hz] = Get_Voltage_Variables(Voltage,FPS_V,AP_th,time_transients,mode)
%mode = 'valleys';  %mode = mode to find: 'peaks' or 'valleys'

xid = findpv2(Voltage,AP_th,mode);  %mode = mode to find: 'peaks' or 'valleys'

[inst_freq,spike_time,~] = Get_Frequency(xid,Voltage,FPS_V); % ~ = peaks
b = zeros(1,1);
inst_freq = [b inst_freq];
clear b

Ndecimals = 1;

[frames_with_APs,time_transientsT] = APs_per_frame (spike_time,FPS_V,Ndecimals,time_transients);

l_time = time_transientsT(end); 

frames_ = frames_with_APs(1,:);

frames_ind = frames_ <= l_time; 

frames_avals = frames_(frames_ind );

    %   Number of APs per frame

[Aps_in_frames_bins,~] = ismember(time_transientsT,frames_avals); % ~ = LY

b = frames_with_APs(2,1:size(frames_avals,2));

newFrames = [time_transientsT; Aps_in_frames_bins]; 

for h = 1 : size(frames_with_APs,2)
    row = find(newFrames(1,:) == frames_with_APs(1,h));
    newFrames(2,[row(2:end)]) = 0;
end


new_Aps_in_frames_bin = newFrames(2,:) >= 1;

PA_inference = zeros(size(new_Aps_in_frames_bin),'like',b);

PA_inference(new_Aps_in_frames_bin) = b;
%PA_inference(Aps_in_frames_bins) = b; for video frames 0.100 interval

  % Get APs per second (Hz)

matrix = [time_transientsT; PA_inference];
max_matrix = round(max (matrix(1:end)));
[frames,Hz] = Get_Hertz (matrix,max_matrix);
end