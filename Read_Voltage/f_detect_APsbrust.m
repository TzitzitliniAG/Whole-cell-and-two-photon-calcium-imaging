%% Tzitzitlini Alejandre ---- last update 2/10/2026
function [col_start,col_end,sum_APs,burst_seconds] = f_detect_APsbrust (speaktime_idx2,Gauss_binary_signal,time_voltage,FPS_V,time_transients,APs_per_frame)    
    
    for i = 1:size(speaktime_idx2,2)
        if i < size(speaktime_idx2,2)
        val1(i) = speaktime_idx2(:,i);
        val2(i) = speaktime_idx2(:,i+1);
        total_burts{i,:} = (Gauss_binary_signal(val1(i):val2(i)-1,1));
        total_APs{i,:} = (APs_per_frame(val1(i):val2(i)-1,1));
        sum_burst(i,:) = sum(total_burts{i,:});
        sum_APs(i,:) = sum(total_APs{i,:});
        time_burst{i,:} = (time_voltage(val1(i):val2(i)-1,1));
        end
    end 
    burst_seconds = sum_burst/10;

    
    for i = 1:size(total_burts,1)
    lastOneIdx(i) = find(total_burts{i,:} == 1, 1, 'last');
    trimmedTime{i,:} = time_burst{i,1}(1:lastOneIdx(i));
    endtime(i) = trimmedTime{i,1}(end,1)*10000;
    %select_singleAP (i,:) = numel(trimmedTime{i,:})<30;
    end

    Ndecimals = 1;
    NStim = 1;     %number of stimulus
    % get burst start time
    [start.frames_with_APs,time_transientsT,~] = APs_per_frame_stim (speaktime_idx2,FPS_V,Ndecimals,time_transients);
    % get burst end time
    [fin.frames_with_APs,~,~] = APs_per_frame_stim (endtime,FPS_V,Ndecimals,time_transients);
    
    burst_num = sum(start.frames_with_APs(2,:))/NStim;
    [stim_in_frames_start] = ismember(time_transientsT,start.frames_with_APs(1,:)); % ~ = LY
    [stim_in_frames_end] = ismember(time_transientsT,fin.frames_with_APs(1,:)); % ~ = LY
    
    startFrame = [time_transientsT; stim_in_frames_start]; 
    endFrame = [time_transientsT; stim_in_frames_end]; 
        % onces identify the rows with frames, chose just one of them and put a zero en the others. 
    for h = 1 : burst_num-1
        row_Start = find(startFrame(1,:) == start.frames_with_APs(1,h));
        row_End = find(endFrame(1,:) == fin.frames_with_APs(1,h));
    
        startFrame(2,[row_Start(2:end)]) = 0;    % add zero
        endFrame(2,[row_End(2:end)]) = 0;   % add zero
    end
    for i = 1:size(burst_num,1)
        % value of the ROW where the stim start and end
    [~, col_start] = find(startFrame(2,:) == 1); 
    [~, col_end] = find(endFrame(2,:) == 1);
    end
end