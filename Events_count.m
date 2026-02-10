
%% GCamp8f
Dir.A = 'H:\Tzitzi\Pry_analisys\GCamp8f';
addpath (Dir.A)
burst{1,1} = load('GCamp8fLinearR_1.mat', 'burst');
plateau{1,1} = load('GCamp8fLinearR_1.mat','plateau');
time{1,1} = load('GCamp8fLinearR_1.mat', 'Par_Ca');
%% GCamp8m
Dir.B = 'H:\Tzitzi\Pry_analisys\GCamp8m';
addpath (Dir.B)
burst{2,1} = load('GCamp8mLinearR_1.mat', 'burst');
burst{3,1} = load('GCamp8mLinearR_2.mat', 'burst');
burst{4,1} = load('GCamp8mLinearR_3.mat', 'burst');
plateau{2,1} = load('GCamp8mLinearR_1.mat', 'plateau');
plateau{3,1} = load('GCamp8mLinearR_2.mat', 'plateau');
plateau{4,1} = load('GCamp8mLinearR_3.mat', 'plateau');
time{2,1} = load('GCamp8mLinearR_1.mat', 'Par_Ca');
time{3,1} = load('GCamp8mLinearR_2.mat', 'Par_Ca');
time{4,1} = load('GCamp8mLinearR_3.mat', 'Par_Ca');
%% %% GCamp6s tigres
Dir.C = 'H:\Tzitzi\Pry_analisys\Tigre_Gcamp6s';
addpath (Dir.C)
burst{5,1} = load('Tigre_GCamp6sLinearR_1.mat', 'burst');
burst{6,1} = load('Tigre_GCamp6sLinearR_2.mat', 'burst');
burst{7,1} = load('Tigre_GCamp6sLinearR_3.mat', 'burst');
plateau{5,1} = load('Tigre_GCamp6sLinearR_1.mat', 'plateau');
plateau{6,1} = load('Tigre_GCamp6sLinearR_2.mat', 'plateau');
plateau{7,1} = load('Tigre_GCamp6sLinearR_3.mat', 'plateau');
time{5,1} = load('Tigre_GCamp6sLinearR_1.mat', 'Par_Ca');
time{6,1} = load('Tigre_GCamp6sLinearR_2.mat', 'Par_Ca');
time{7,1} = load('Tigre_GCamp6sLinearR_3.mat', 'Par_Ca');
%cell{8,1} = load('Tigre_GCamp6sLinearR_4.mat', 'FIT');
%% GCamp6s 
Dir.D = 'H:\Tzitzi\Pry_analisys\Gcamp6s';
addpath (Dir.D)
burst{8,1} = load('GCamp6sLinearR_1.mat', 'burst');
burst{9,1} = load('GCamp6sLinearR_2.mat', 'burst');
burst{10,1} = load('GCamp6sLinearR_3.mat', 'burst');
plateau{8,1} = load('GCamp6sLinearR_1.mat', 'plateau');
plateau{9,1} = load('GCamp6sLinearR_2.mat', 'plateau');
plateau{10,1} = load('GCamp6sLinearR_3.mat', 'plateau');
time{8,1} = load('GCamp6sLinearR_1.mat', 'Par_Ca');
time{9,1} = load('GCamp6sLinearR_2.mat', 'Par_Ca');
time{10,1} = load('GCamp6sLinearR_3.mat', 'Par_Ca');
%% DATA FIT linear.rsquare
for i = 1:size(burst,1)
    total_events(i,1) =  numel(burst{i,1}.burst.speaktime_idx);
    total_events_new(i,1) =  burst{i,1}.burst.new_burst_num;
    single_APs(i,1) =  numel(burst{i,1}.burst.singleAPs);
    single_plateau (i,1) =  numel(plateau{i,1}.plateau.single);
    plateau_burst (i,1) =  numel(plateau{i,1}.plateau.inburst);
    time_record (i,1) = time{i,1}.Par_Ca.frame_relativeTime; 
end
burst_APs = total_events_new - (single_APs+single_plateau+plateau_burst);
discarded_events = total_events - total_events_new;

T = table (single_APs,burst_APs,single_plateau,plateau_burst, ...
    total_events_new,total_events,time_record,discarded_events, ...
    delete,delete);

    deleted.AP = [4 0 3 0 3 10 6 3 8 2]';
    deleted.APburst = [3 0 8 8 15 10 13 2 15 0]';
    deleted.Plat = [3 12 5 16 7 4 7 2 9 18]';
    deleted.Platburst = [2 0 8 1 15 5 4 0 6 73]';
    deleted.Total = [12 12 25 40 29 30 7 38 93]';

    min = round(time_record/60);

totalPlat = (single_plateau+plateau_burst+deleted.Plat+deleted.Platburst) ./ min;
totalAP = (single_APs+burst_APs+deleted.AP+deleted.APburst) ./ min;

data_total = {totalPlat, totalAP};
t_total_stat = stats_table(data_total,1); 

