%% Tzitzitlini Alejandre ---- last update 2/102026
function T = stats_table(data, n)
% STATS_TABLE  Compute descriptive statistics (Mean, Std, Median, SEM)
% for variable-length treatment groups.
%
% Usage:
%   T = stats_table(data, n)
% 
% Inputs:
%   data - cell array where each cell contains a numeric vector 
%          (e.g. {control, treat1, treat2, ...})
%   n    - number of treatments (excluding control)
%
% Output:
%   T - table with mean, std, median, and SEM for each group.

% Example:
% data = {randn(10,1), randn(15,1)+1, randn(12,1)+2};
% T = stats_table(data, 2)

    % Generate column (row) names
    col_names = [{'control'}, arrayfun(@(x) sprintf('treatment%d', x), 1:n, 'UniformOutput', false)];
    
    % Preallocate arrays
    means   = nan(1, length(data));
    stds    = nan(1, length(data));
    medians = nan(1, length(data));
    SEM     = nan(1, length(data));
    
    % Loop through each group (cell)
    for i = 1:length(data)
        thisData = data{i};
        means(i)   = mean(thisData, 'omitnan');
        stds(i)    = std(thisData, 'omitnan');
        medians(i) = median(thisData, 'omitnan');
        SEM(i)     = std(thisData, 'omitnan') / sqrt(numel(thisData));
    end
    
    % Create results table
    T = table(means', stds', medians', SEM', ...
        'VariableNames', {'Mean','Std','Median','SEM'}, ...
        'RowNames', col_names);
end
