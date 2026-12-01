function [frames_with_APs,time_transientsT,last_matrix] = APs_per_frame_stim (spike_time,FPS_V,Ndecimals,time_transients,NStim)

spike_time_frames = spike_time/FPS_V;
decimls = 10.^Ndecimals ;
spike_time_frames = round(decimls*spike_time_frames)/decimls;
time_transientsT = round(decimls*time_transients)/decimls;

spike_in_frame = ones(size(spike_time_frames),'like',spike_time_frames);
spike_per_frame = [spike_time_frames; spike_in_frame];

size_m = size(spike_per_frame,2);

AP_per_frame = zeros (size_m,1);

j = 1;
for h = 1 : size_m

    if spike_per_frame(1,h) ~= spike_per_frame(1, 1 : size_m)

    AP_per_frame(j,1) = 1;

    else 

    if_is_equal = spike_per_frame(1,h) == spike_per_frame(1,1:size(spike_per_frame,2));

    new_matrix = [spike_per_frame ; if_is_equal];

    select_ones = new_matrix(:,new_matrix(3,:) == 1);

    AP_per_frame(j,1) = sum (select_ones(3,:));
    
    find_last_frame = find(new_matrix(3,1:end));

    last_frame = find_last_frame(end);

    j = last_frame;
    end
j = j+1;
end


num_stim = zeros(1,size_m);
n = 1;
for i = 1:size_m-1
    if spike_time_frames(1,i)-spike_time_frames(1,i+1) <= -1
    num_stim(1,i) = n;
    n = n+1;
    end
end

last_matrix = [spike_time_frames' AP_per_frame(1:size_m) num_stim'];
last_matrix = last_matrix';
frames_with_APs = last_matrix(:,last_matrix(2,:) >= 1);