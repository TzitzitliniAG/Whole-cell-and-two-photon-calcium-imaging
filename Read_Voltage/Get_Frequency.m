function [Freq,SpikeTime,Peaks] = Get_Frequency(Xid,Data_V,sampleRate)

Peaks = max(Xid);
st = zeros(1,Peaks);
SpikeTime = zeros(1,Peaks);

% Get ISI
for p = 1:Peaks
    ip = find(Xid==p);
    peak = Data_V(ip);
    [~,max_peak] = max(peak);         % Amplitude & Rise time
    SpikeTime(p) = ip(max_peak);         % Spike time index
    st(p) = SpikeTime(p)/sampleRate;     % Spike time [s]
end 
isi = diff(st);                       % Inter-Spike Interval
Freq = 1./isi; % Get the frequency

end