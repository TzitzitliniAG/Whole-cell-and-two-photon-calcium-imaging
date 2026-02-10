function [col_start,col_end,number_frames,stim_start_time,stim_end_time,startFrame,endFrame] = Identify_Estims(frames_with_APs,NStim,burst_num,time_transientsT)

stim_matrix = zeros(NStim,burst_num); % prelocate matrix
j = 0;
for i = 1 : size(stim_matrix,2)

    positive = frames_with_APs(1,1+j)+1 >  frames_with_APs(1,:);   %get stim start
    %positive = frames_with_APs(1,1+j) + 3 >  frames_with_APs(1,:);   %get stim start
    negative =  frames_with_APs(1,:) >= frames_with_APs(1,1+j);     %get stim end
    
    new_matrix = [frames_with_APs; positive+negative];  %detect period of stim burst

    select_stim = new_matrix(:,new_matrix(4,:) > 1); % select period of stim burst

    if size(select_stim,2) < NStim % if the stim has lest frames 
    sz = size(select_stim,2);       % frame size
    miss_Nstim = NStim-sz;          % how many frame it is missing?
    for y = 1:miss_Nstim            % For all the frames that are missed
    select_stim(1,sz+y) = select_stim(1,sz); 
    end
    end

    stim_matrix(1:size(select_stim,2),i) = select_stim(1,:)'; % order matrix, adding frames with stim

    [~, col_last_one] = find(positive == 1); % First element of each stimulus to identify the next stim
    
    j = col_last_one (1,end);
end
stim_matrix = stim_matrix(1:NStim,:);   % select important elements of stimuli matrix
stim_start_time =stim_matrix(1,:);  % start time of each stimulus (burst)
stim_end_time = stim_matrix(end,:);  % end time of each stimulus (burst)

    %  Identify Stimuli in calcium frames

[stim_in_frames_start] = ismember(time_transientsT,stim_start_time); % ~ = LY
[stim_in_frames_end] = ismember(time_transientsT,stim_end_time); % ~ = LY

    % Because it is 30 Hz it should be at least 3 rows with the same value of a calcium frame
    % Find stim frames in calcium frames

startFrame = [time_transientsT; stim_in_frames_start]; 
endFrame = [time_transientsT; stim_in_frames_end]; 

    % onces identify the rows with frames, chose just one of them and put a zero en the others. 
for h = 1 : size(frames_with_APs,2)
    row_Start = find(startFrame(1,:) == frames_with_APs(1,h));
    row_End = find(endFrame(1,:) == frames_with_APs(1,h));

    startFrame(2,[row_Start(2:end)]) = 0;    % add zero
    endFrame(2,[row_End(2:end)]) = 0;   % add zero
end

    % value of the ROW where the stim start and end
[~, col_start] = find(startFrame(2,:) == 1);    
[~, col_end] = find(endFrame(2,:) == 1);

% calculate the number of calcium frames with the stim burst
number_frames = col_end(1,1) - col_start(1,1); 

end