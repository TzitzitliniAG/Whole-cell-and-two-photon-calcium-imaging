function PP_binary = f_binary_PP(recording_method,spike_time,PP_threshold)
    V = recording_method; 

    AP_idx = spike_time(:);
    Fs = 10000;
    %% PARAMETERS
   
    % reference used by AP detection
    AP_reference = 'peak';  % 'peak' or 'threshold'
    switch AP_reference
        case 'peak'
            % Bhatia et al. 2026
            before_ms = 0.25;
            after_ms  = 6.4;
        case 'threshold'
            % Bittner et al. 2015
            before_ms = 0.26;
            after_ms  = 3.4;
    end
    
    nBefore = round(before_ms*Fs/1000);
    nAfter  = round(after_ms*Fs/1000);
    
    % Approximately 20 ms, centered moving average
    smooth_ms = 20;
    nSmooth = 2*round(smooth_ms*Fs/2000) + 1;
    % PROCESS ALL CELLS
        Vm = double(V(:));
        N = numel(Vm);
    
        % Detected AP locations
        spikes = round(AP_idx(:));
        spikes = spikes(isfinite(spikes));
        spikes = unique(spikes(spikes>=1 & spikes<=N));
        % Mark samples around each AP
        mask = false(N,1);
        for k = 1:numel(spikes)
            a = max(1,spikes(k)-nBefore);
            b = min(N,spikes(k)+nAfter);
            mask(a:b) = true;
        end
        % Remove AP-associated samples
        Vm_clean = Vm;
        Vm_clean(mask) = NaN;
    
        % Find valid samples for interpolation
        valid = find(isfinite(Vm_clean));
    
   
        % Interpolate only masked samples between valid points
        missing = find(mask & ...
            (1:N)' > valid(1) & ...
            (1:N)' < valid(end));
    
        Vm_clean(missing) = interp1( ...
            valid,Vm_clean(valid),missing,'linear');
    
        % Smooth spike-free Vm
        Vm_filtered = movmean(Vm_clean,nSmooth, ...
            'omitnan','Endpoints','shrink');
    
        % Preserve undefined samples at recording edges
        Vm_filtered(~isfinite(Vm_clean)) = NaN;
    
        % Save
        Vm_noAP = Vm_clean;
        Vm_smooth = Vm_filtered;

        fprintf('%d APs removed (%.1f%% masked)\n', ...
            numel(spikes),100*nnz(mask)/N);
   
    %% PARAMETERS
    %PP_threshold = -35;     % mV
    minDuration_ms = 10;    % Minimum duration above threshold
    minSamples = ceil(minDuration_ms * Fs / 1000);
   

    Vm = Vm_smooth;
    % Binary signal: 1 above threshold, 0 otherwise
    PP_binary = isfinite(Vm) & Vm > PP_threshold;
    % Identify continuous periods above threshold
    transitions = diff([false; PP_binary; false]);
    onset = find(transitions == 1);
    offset = find(transitions == -1) - 1;
    % Duration of each continuous period
    duration = offset - onset + 1;
    % Remove periods shorter than minimum duration
    for k = 1:numel(onset)
        if duration(k) < minSamples
            PP_binary(onset(k):offset(k)) = false;
        end
    end

%% SELECT CELL
    %{
    Vm = V(:);
    t = (0:numel(Vm)-1)'/Fs;
        
    figure('Color','w');
    tiledlayout(3,1,'TileSpacing','compact');
    
    ax(1) = nexttile;
    plot(t,Vm,'k');
    ylabel('Vm (mV)');
    title('Original Vm');
    box off;
    
    ax(2) = nexttile;
    plot(t,Vm,'Color',[.8 .8 .8]); hold on;
    plot(t,Vm_noAP,'b');
    ylabel('Vm (mV)');
    title('AP removal + linear interpolation');
    box off;
    
    ax(3) = nexttile;
    plot(t,Vm,'Color',[.85 .85 .85]); hold on;
    plot(t,Vm_smooth,'r', ...
        'LineWidth',1.5);
   plot(t,PP_binary,'k', ...
        'LineWidth',1.5);
    
    yline(PP_threshold,'--k','Threshold -35 mV');
    
    ylabel('Vm (mV)');
    xlabel('Time (s)');
    title('Spike-free Vm + 20 ms boxcar');
    box off;
    
    % Synchronize subplot axes
    linkaxes(ax,'x');
    %}
end