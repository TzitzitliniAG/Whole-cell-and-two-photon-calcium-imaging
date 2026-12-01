%Tzitzitlini Alejandre ---- last update 2/10/2026
function [norm_gauss_APs,norm_gauss_platou] = f_gauss(binary_signal,APs_per_frame)

sigma_ms = 100; % Standard deviation in ms
fs = 10000;
sigma_samples = sigma_ms * fs / 1000;

% Kernel
kernel_size = round(6 * sigma_samples);
x = linspace(-3*sigma_samples, 3*sigma_samples, kernel_size);
gaussian_kernel = exp(-x.^2 / (2*sigma_samples^2));
gaussian_kernel = gaussian_kernel / sum(gaussian_kernel);

% Convolve
smoothed_binary = conv(double(binary_signal), gaussian_kernel, 'same');
smoothed_APs = conv(double(APs_per_frame), gaussian_kernel, 'same');

max_binary = max(smoothed_binary);
max_APs = max(smoothed_APs);

norm_gauss_platou = smoothed_binary/max_binary;
norm_gauss_APs = smoothed_APs/max_APs;

end 
