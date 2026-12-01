%% ============================================================
% RECLASSIFY EVENTS AND REBUILD FIT VARIABLES
% ============================================================
function FIT = f_correct_classification (D,max_deltaf_f)
nCells = numel(D);
    for i = 1:nCells
    
        % Original event-level variables
        FIT{i}.x_APs       = D{i}.FIT.APs.x(:);
        FIT{i}.x_halfwidth = D{i}.FIT.burst.x(:);
        FIT{i}.y_norm      = D{i}.FIT.burst.y(:);
        FIT{i}.y           = FIT{i}.y_norm .* max_deltaf_f(i);

        FIT{i}.burst_time  = D{i}.Filter.per_burst_time;
    
        % AP number, suprathreshold duration (ms), calcium amplitude
        APs      = FIT{i}.x_APs;
        duration = FIT{i}.x_halfwidth;
        amp_norm = FIT{i}.y_norm;
    
        % Verify corresponding event lengths
        assert(numel(APs) == numel(duration) && ...
               numel(APs) == numel(amp_norm), ...
               'Event vector length mismatch in neuron %d',i);
    
        %% Reclassification based on original criterion
    
        % Threshold: 5 ms per AP
        threshold = 5 .* APs;
    
        % Valid events
        valid = isfinite(APs) & APs >= 1 & ...
                isfinite(duration) & ...
                isfinite(amp_norm);
    
        % Plateau: suprathreshold duration >= 5 ms per AP
        idxPlateau = valid & duration >= threshold;
    
        % Single AP: exactly one AP, without plateau
        idxSingle = valid & APs == 1 & ~idxPlateau;
    
        % AP burst: two or more APs, without plateau
        idxBurst = valid & APs >= 2 & ~idxPlateau;
    
        %% Store corrected event indices
    
        FIT{i}.rows_single_AP = find(idxSingle);
        FIT{i}.rowsBurst_AP   = find(idxBurst);
        FIT{i}.rows_plateau   = find(idxPlateau);
    
        %% ---------------- Single AP ----------------
    
        FIT{i}.SingleAP.time = duration(idxSingle);
        FIT{i}.SingleAP.amp_norm = amp_norm(idxSingle);
        FIT{i}.SingleAP.amp = ...
            amp_norm(idxSingle) .* max_deltaf_f(i);
    
        %% ---------------- AP bursts ----------------
    
        FIT{i}.burstAPs.time = duration(idxBurst);
        FIT{i}.burstAPs.amp_norm = amp_norm(idxBurst);
        FIT{i}.burstAPs.amp = ...
            amp_norm(idxBurst) .* max_deltaf_f(i);
    
        %% ---------------- Plateau ----------------
    
        FIT{i}.plateau.time = duration(idxPlateau);
        FIT{i}.plateau.amp_norm = amp_norm(idxPlateau);
        FIT{i}.plateau.amp = ...
            amp_norm(idxPlateau) .* max_deltaf_f(i);
    
        %% Verify classification
    
        nSingle  = sum(idxSingle);
        nBurst   = sum(idxBurst);
        nPlateau = sum(idxPlateau);
    
        assert(nSingle + nBurst + nPlateau == sum(valid), ...
            'Classification mismatch in neuron %d',i);
    
        fprintf(['Neuron %d: Single AP = %d | ' ...
                 'AP burst = %d | Plateau = %d\n'], ...
            i,nSingle,nBurst,nPlateau);
    
    end
end