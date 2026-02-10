close all
clear all


path = 'G:\NewData_Pyramidal\29jun2025_pry\Vstim-003';
addpath(path)
Par_VR.VoltageRecording = ('Vstim-003_Cycle00001_VoltageRecording_001.csv');

Par_VR.VR  = readtable(Par_VR.VoltageRecording);
Par_VR.time_voltage = Par_VR.VR.Time_ms_/1000;    % ms to seconds
Par_VR.Voltage = Par_VR.VR.Voltage1*100;
Par_VR.Current = Par_VR.VR.Current1*100;
%recording_method = Par_VR.Voltage; % Current or Voltage
recording_method = smooth(Par_VR.Voltage,10);
f1 = figure;
plotLine(Par_VR.time_voltage,recording_method,[0.3 0.3 0.3])


saveas(f1,[path,'\' 'voltage.png'])

