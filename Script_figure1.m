
load('H:\Tzitzi\Pry_analisys\GCamp8f\1_14Julio2022\control_data.mat')

figure;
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
ylim([0  1]); legend('calcium sig')

q4= subplot (s1,1,4);
plot(Par_VR.time_voltage,recording_method,'k')
ylim([-85  30])
linkaxes([q1 q2 q3 q4], 'x'); legend('voltage')
xlim([160 200])

set(gcf,'pos',[1000 500 250 200]) %(X,Y,L,H)
%%
figure;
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
ylim([0.08  0.3]); legend('calcium sig')

q4= subplot (s1,1,4);
plot(Par_VR.time_voltage,recording_method,'k')
hold on
plot(Par_VR.spike_time / Par_VR.FPS_V, Par_VR.inst_freq / 10,'.')
ylim([-85  30])
linkaxes([q1 q2 q3 q4], 'x'); legend('voltage')
 xlim([165.5 166])

 set(gcf,'pos',[1000 500 250 200]) %(X,Y,L,H)
 %%
 figure;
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
ylim([0.08  0.3]); legend('calcium sig')

q4= subplot (s1,1,4);
plot(Par_VR.time_voltage,recording_method,'k')
hold on
plot(Par_VR.spike_time / Par_VR.FPS_V, Par_VR.inst_freq / 10,'.')
ylim([-85  30])
linkaxes([q1 q2 q3 q4], 'x'); legend('voltage')
xlim([190.5 191])
% saveas(gcf,'AP.emf')


set(gcf,'pos',[1000 500 250 500]) %(X,Y,L,H)

%% Burst example

xlim([-5  40]);
ylim([-0.03  0.05]);
ylim([-0.5 2]);
xlim([319 329]);

ylim([0  0.33]);
ylim([-0.05  1.05]);
ylim([-80  15]);
ylim([-0.1 1]);
xlim([0 6]);