function [smoothed,removed] = Remove_Oscillations(signal,percentage)
% Remove slow oscillations substracting the smoothed 'loess' signal from the original signal
%
%       [smoothed,removed]= Remove_Oscillations(signal,percentage)
%
%       default: percentage = 0.01;
%
% By Jesus Perez-Ortega april-2018
% modified Feb 2021

if nargin==1
    percentage = 0.01;
end

% quadratic fit
removed = smooth(signal,percentage,'loess'); %'loess', 'rloess' (calcio)

% substract the quadratic fit
smoothed = signal-removed;