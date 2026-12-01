%Tzitzitlini Alejandre ---- last update 2/10/2026
function [APs_number,avg_freq] = f_detect_APsNumber (speaktime_idx2,APs,inst_freq,time_voltage)    
    
    for i = 1:size(speaktime_idx2,2)
        if i < size(speaktime_idx2,2)
        val1(i) = speaktime_idx2(:,i);
        val2(i) = speaktime_idx2(:,i+1);
        total_burts{i,:} = (APs(val1(i):val2(i)-1,1));
        sum_burst(i,:) = sum(total_burts{i,:});
        time_burst{i,:} = (time_voltage(val1(i):val2(i)-1,1));
        burst_duration(i,:) = time_burst{i,:}(end,1) - time_burst{i,:}(1,1); %seconds
        end
    end 

   APs_number = sum_burst;
   %{
j=0;
for i = 1:size(sum_burst,1)

    freq{i,:} = inst_freq(1,1+j:j+sum_burst(i,:));
    j = sum(sum_burst(1:i,:));
    avg_freq (i,:) = mean (freq{i,:}(2:sum_burst(i,:)));
end
   %}
   j = 0;

for i = 1:size(sum_burst,1)
    nSpikes = sum_burst(i);
    if nSpikes >= 2
        freq{i} = inst_freq(j+1 : j+nSpikes-1);
        avg_freq(i,1) = mean(freq{i});
    else
        freq{i} = [];
        avg_freq(i,1) = NaN;
    end
    j = j + nSpikes;
end