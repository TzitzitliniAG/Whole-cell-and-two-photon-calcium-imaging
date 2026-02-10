function [APs_gauss,APs_per_frame] = f_smooth_gauss_TA (recording,AP_th,mode_spike,FPS_V,smooth_win)
frames_num = length(recording);
length_transients = 1:frames_num;
frame_time = length_transients;
        % APs per stim
xid = findpv2(recording,AP_th,mode_spike);  %mode = mode to find: 'peaks' or 'valleys'
[~,spike_time,~] = Get_Frequency(xid,recording,FPS_V); % ~ = peaks
[APs_per_frame,~] = ismember(frame_time',spike_time');

%smooth_win = 100; % ms
frame_dur = 1000/FPS_V;%ms
APs_gauss = f_smooth_gauss(APs_per_frame', smooth_win/frame_dur);
APs_gauss = APs_gauss*1000;
end
