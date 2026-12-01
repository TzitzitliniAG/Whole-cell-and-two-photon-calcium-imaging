function spikeD = f_spike_comparison (Par_VR)
%% Compare two AP detection methods
% Original method: voltage threshold
A = sort(Par_VR.spike_time(:));
% New method: dV/dt threshold
B = sort(Par_VR.spike_time_dVdt(:));

tol_ms = 2;            % Matching tolerance (ms)
tol = tol_ms / 1000;   % Convert to seconds

% assumes A and B contain spike times in seconds.
nA = numel(A);
nB = numel(B);
%% Match spikes (one-to-one)
i = 1;
j = 1;
matched_A = [];
matched_B = [];
lags = [];
while i <= nA && j <= nB
    dt = B(j) - A(i);
    if abs(dt) <= tol
        matched_A(end+1,1) = A(i);
        matched_B(end+1,1) = B(j);
        lags(end+1,1) = dt;
        i = i + 1;
        j = j + 1;
    elseif dt < -tol
        j = j + 1;
    else
        i = i + 1;
    end
end

%% Calculate metrics
spikeD.Matched = numel(matched_A);
spikeD.n_original = nA;
spikeD.n_derivative_method  = nB;
spikeD.only_A = nA - spikeD.Matched;
spikeD.only_B = nB - spikeD.Matched;
spikeD.Precision = spikeD.Matched / nB;  % A used as reference
spikeD.Recall = spikeD.Matched / nA;
spikeD.F1_score = 2*spikeD.Matched / (nA+nB);
spikeD.Jaccard = spikeD.Matched / (nA+nB-spikeD.Matched);
spikeD.lags = lags;

fprintf('\n========== AP DETECTION COMPARISON ==========\n');
fprintf('Original method:       %d APs\n', nA);
fprintf('Derivative method:     %d APs\n', nB);
fprintf('Matched APs:           %d\n', spikeD.Matched);
fprintf('Only original:         %d\n', spikeD.only_A);
fprintf('Only derivative:       %d\n', spikeD.only_B);
fprintf('Precision:             %.3f\n', spikeD.Precision);
fprintf('Recall:                %.3f\n', spikeD.Recall);
fprintf('F1 score:              %.3f\n', spikeD.F1_score);
fprintf('Jaccard index:         %.3f\n', spikeD.Jaccard);

if ~isempty(lags)
    fprintf('Median timing offset:  %.3f ms\n', ...
        median(lags)*1000);
    fprintf('Median absolute error: %.3f ms\n', ...
        median(abs(lags))*1000);
end
fprintf('=============================================\n');
%% Plot temporal differences
%{
figure;
histogram(lags*1000, 20);
xlabel('Derivative - Original (ms)');
ylabel('Number of matched APs');
title('Timing differences between detection methods');
xline(0,'k--');
box off;

%% Plot detected spike locations
figure;
hold on;
plot(A, ones(size(A)), 'b|', 'MarkerSize', 14);
plot(B, 2*ones(size(B)), 'r|', 'MarkerSize', 14);
ylim([0.5 2.5]);
yticks([1 2]);
yticklabels({'Original','Derivative'});
xlabel('Time (s)');
title('Comparison of detected AP locations');
box off;
%}
%%
%% Identify APs detected only by the original method
missing_APs = setdiff(A, matched_A);
fprintf('\nAPs detected only by original method:\n');
disp(missing_APs);
% Check the timing agreement more carefully
fprintf('Exactly matching timestamps: %d/%d\n', ...
    sum(lags == 0), numel(lags));
fprintf('Maximum absolute timing difference: %.4f ms\n', ...
    max(abs(lags))*1000);
fprintf('Mean absolute timing difference: %.4f ms\n', ...
    mean(abs(lags))*1000);
end