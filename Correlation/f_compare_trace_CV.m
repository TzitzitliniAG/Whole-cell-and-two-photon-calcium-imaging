function OUT = f_compare_trace_CV( ...
    plateauCell,APCell,CaCell,timeCell,prefix,Kfold,gapSec)

%% ============================================================
% f_compare_trace_CV
%
% Blocked cross-validation of continuous calcium prediction
%
% Models:
%   1. Plateau only
%   2. APs only
%   3. Plateau + APs
%
% INPUTS
%   plateauCell : cell array containing smoothed plateau predictor
%   APCell      : cell array containing smoothed AP predictor
%   CaCell      : cell array containing calcium signal
%   timeCell    : cell array containing calcium time vector
%   prefix      : e.g. "G8" or "G6"
%   Kfold       : number of contiguous CV folds, e.g. 5
%   gapSec      : temporal gap around test block, e.g. 2 sec
%
% OUTPUT
%   OUT = one row per neuron
%
% Main variables:
%   R2_Plateau
%   R2_APs
%   R2_Joint
%   RMSE_Plateau
%   RMSE_APs
%   RMSE_Joint
%   DeltaR2_Plateau_given_APs
%   DeltaR2_APs_given_Plateau
%   r_Plateau_APs
%   VIF
%
% Fold-level diagnostics are stored as cells:
%   FoldR2_Plateau
%   FoldR2_APs
%   FoldR2_Joint
%   FoldVIF
%   FoldNullSSE
%   FoldCalciumSD
%   FoldPlateauTrainSD
%   FoldPlateauTestSD
%   FoldAPTrainSD
%   FoldAPTestSD
%   FoldBeta_Plateau
%   FoldBeta_APs
%
% ============================================================


%% ============================================================
% INITIALIZE
% ============================================================

nCells = numel(plateauCell);

CellID = strings(nCells,1);

R2_Plateau = nan(nCells,1);
R2_APs     = nan(nCells,1);
R2_Joint   = nan(nCells,1);

RMSE_Plateau = nan(nCells,1);
RMSE_APs     = nan(nCells,1);
RMSE_Joint   = nan(nCells,1);

DeltaR2_Plateau_given_APs = nan(nCells,1);
DeltaR2_APs_given_Plateau = nan(nCells,1);

r_Plateau_APs = nan(nCells,1);
VIF            = nan(nCells,1);


% ------------------------------------------------------------
% Fold-level diagnostic variables
% Each cell contains a Kfold x 1 vector
% ------------------------------------------------------------

FoldR2_Plateau = cell(nCells,1);
FoldR2_APs     = cell(nCells,1);
FoldR2_Joint   = cell(nCells,1);

FoldVIF = cell(nCells,1);

FoldNullSSE = cell(nCells,1);
FoldCalciumSD = cell(nCells,1);

FoldPlateauTrainSD = cell(nCells,1);
FoldPlateauTestSD  = cell(nCells,1);

FoldAPTrainSD = cell(nCells,1);
FoldAPTestSD  = cell(nCells,1);

FoldBeta_Plateau = cell(nCells,1);
FoldBeta_APs     = cell(nCells,1);


%% ============================================================
% LOOP THROUGH CELLS
% ============================================================

for i = 1:nCells

    %% --------------------------------------------------------
    % Get signals
    % ---------------------------------------------------------

    P = plateauCell{i}(:);
    A = APCell{i}(:);
    Y = CaCell{i}(:);
    t = timeCell{i}(:);

    CellID(i) = prefix + "_" + string(i);


    %% --------------------------------------------------------
    % Make all vectors identical length
    % ---------------------------------------------------------

    N = min([ ...
        numel(P), ...
        numel(A), ...
        numel(Y), ...
        numel(t)]);

    P = P(1:N);
    A = A(1:N);
    Y = Y(1:N);
    t = t(1:N);


    %% --------------------------------------------------------
    % Remove invalid samples
    % ---------------------------------------------------------

    good = ...
        isfinite(P) & ...
        isfinite(A) & ...
        isfinite(Y) & ...
        isfinite(t);

    P = P(good);
    A = A(good);
    Y = Y(good);
    t = t(good);

    N = numel(Y);


    %% --------------------------------------------------------
    % Basic checks
    % ---------------------------------------------------------

    if N < 50
        warning('%s has too few samples.',CellID(i))
        continue
    end

    if std(P) == 0
        warning('%s has constant Plateau predictor.',CellID(i))
        continue
    end

    if std(A) == 0
        warning('%s has constant AP predictor.',CellID(i))
        continue
    end

    if std(Y) == 0
        warning('%s has constant calcium signal.',CellID(i))
        continue
    end


    %% ========================================================
    % WHOLE-RECORDING PREDICTOR CORRELATION
    % =========================================================

    rPA = corr(P,A,'Rows','complete');

    r_Plateau_APs(i) = rPA;

    if abs(rPA) < 1
        VIF(i) = 1/(1-rPA^2);
    else
        VIF(i) = Inf;
    end


    %% ========================================================
    % CONVERT TEMPORAL GAP FROM SECONDS TO SAMPLES
    % =========================================================

    dt = median(diff(t),'omitnan');

    if ~isfinite(dt) || dt <= 0

        gapN = 0;

    else

        gapN = round(gapSec/dt);

    end


    %% ========================================================
    % CREATE CONTIGUOUS CV BLOCKS
    % =========================================================

    K = min(Kfold,N);

    edges = round(linspace(1,N+1,K+1));


    %% --------------------------------------------------------
    % Predictions across complete recording
    % ---------------------------------------------------------

    predP    = nan(N,1);
    predA    = nan(N,1);
    predJ    = nan(N,1);
    predNull = nan(N,1);


    %% --------------------------------------------------------
    % Fold diagnostics
    % ---------------------------------------------------------

    foldR2_P = nan(K,1);
    foldR2_A = nan(K,1);
    foldR2_J = nan(K,1);

    foldVIF = nan(K,1);

    foldNullSSE = nan(K,1);
    foldCalciumSD = nan(K,1);

    foldPlateauTrainSD = nan(K,1);
    foldPlateauTestSD  = nan(K,1);

    foldAPTrainSD = nan(K,1);
    foldAPTestSD  = nan(K,1);

    foldBetaP = nan(K,1);
    foldBetaA = nan(K,1);


    %% ========================================================
    % CROSS-VALIDATION LOOP
    % =========================================================

    for k = 1:K

        %% ----------------------------------------------------
        % Define contiguous held-out block
        % -----------------------------------------------------

        testStart = edges(k);
        testEnd   = edges(k+1)-1;

        testIdx = false(N,1);
        testIdx(testStart:testEnd) = true;


        %% ----------------------------------------------------
        % Training samples
        %
        % Remove:
        %   test block
        %       +
        %   temporal gap before/after block
        % -----------------------------------------------------

        trainIdx = true(N,1);

        gapStart = max(1,testStart-gapN);
        gapEnd   = min(N,testEnd+gapN);

        trainIdx(gapStart:gapEnd) = false;


        if sum(trainIdx) < 20
            continue
        end


        %% ====================================================
        % MODEL 1: PLATEAU ONLY
        % =====================================================

        mdlP = fitlm( ...
            P(trainIdx), ...
            Y(trainIdx));

        yPredP = predict( ...
            mdlP, ...
            P(testIdx));

        predP(testIdx) = yPredP;


        %% ====================================================
        % MODEL 2: APs ONLY
        % =====================================================

        mdlA = fitlm( ...
            A(trainIdx), ...
            Y(trainIdx));

        yPredA = predict( ...
            mdlA, ...
            A(testIdx));

        predA(testIdx) = yPredA;


        %% ====================================================
        % MODEL 3: PLATEAU + APs
        % =====================================================

        Xtrain = [ ...
            P(trainIdx), ...
            A(trainIdx)];

        Xtest = [ ...
            P(testIdx), ...
            A(testIdx)];

        mdlJ = fitlm( ...
            Xtrain, ...
            Y(trainIdx));

        yPredJ = predict( ...
            mdlJ, ...
            Xtest);

        predJ(testIdx) = yPredJ;


        %% ====================================================
        % NULL MODEL
        %
        % Prediction is mean calcium in TRAINING data
        % =====================================================

        trainMean = mean( ...
            Y(trainIdx), ...
            'omitnan');

        yPredNull = repmat( ...
            trainMean, ...
            sum(testIdx), ...
            1);

        predNull(testIdx) = yPredNull;


        %% ====================================================
        % FOLD-SPECIFIC R2
        % =====================================================

        Ytest = Y(testIdx);

        SSE0 = sum( ...
            (Ytest-yPredNull).^2);

        SSE_P = sum( ...
            (Ytest-yPredP).^2);

        SSE_A = sum( ...
            (Ytest-yPredA).^2);

        SSE_J = sum( ...
            (Ytest-yPredJ).^2);


        % Important:
        % Very small SSE0 can create extremely negative R2
        % even if absolute prediction error is not enormous.

        if SSE0 > eps

            foldR2_P(k) = 1 - SSE_P/SSE0;
            foldR2_A(k) = 1 - SSE_A/SSE0;
            foldR2_J(k) = 1 - SSE_J/SSE0;

        end


        %% ====================================================
        % FOLD DIAGNOSTICS
        % =====================================================

        foldNullSSE(k) = SSE0;

        foldCalciumSD(k) = ...
            std(Ytest,'omitnan');

        foldPlateauTrainSD(k) = ...
            std(P(trainIdx),'omitnan');

        foldPlateauTestSD(k) = ...
            std(P(testIdx),'omitnan');

        foldAPTrainSD(k) = ...
            std(A(trainIdx),'omitnan');

        foldAPTestSD(k) = ...
            std(A(testIdx),'omitnan');


        %% ----------------------------------------------------
        % Predictor correlation inside training fold
        % -----------------------------------------------------

        rTrain = corr( ...
            P(trainIdx), ...
            A(trainIdx), ...
            'Rows','complete');

        if abs(rTrain) < 1
            foldVIF(k) = 1/(1-rTrain^2);
        else
            foldVIF(k) = Inf;
        end


        %% ----------------------------------------------------
        % Joint model coefficients
        %
        % fitlm:
        % b(1) = intercept
        % b(2) = Plateau
        % b(3) = APs
        % -----------------------------------------------------

        b = mdlJ.Coefficients.Estimate;

        if numel(b) >= 3

            foldBetaP(k) = b(2);
            foldBetaA(k) = b(3);

        end

    end


    %% ========================================================
    % SAVE FOLD RESULTS
    % =========================================================

    FoldR2_Plateau{i} = foldR2_P;
    FoldR2_APs{i}     = foldR2_A;
    FoldR2_Joint{i}   = foldR2_J;

    FoldVIF{i} = foldVIF;

    FoldNullSSE{i} = foldNullSSE;
    FoldCalciumSD{i} = foldCalciumSD;

    FoldPlateauTrainSD{i} = foldPlateauTrainSD;
    FoldPlateauTestSD{i}  = foldPlateauTestSD;

    FoldAPTrainSD{i} = foldAPTrainSD;
    FoldAPTestSD{i}  = foldAPTestSD;

    FoldBeta_Plateau{i} = foldBetaP;
    FoldBeta_APs{i}     = foldBetaA;


    %% ========================================================
    % CALCULATE OVERALL CROSS-VALIDATED PERFORMANCE
    %
    % Predictions are concatenated across all held-out blocks.
    % =========================================================

    valid = ...
        isfinite(predP) & ...
        isfinite(predA) & ...
        isfinite(predJ) & ...
        isfinite(predNull);

    Yv = Y(valid);

    if numel(Yv) < 10
        warning('%s has insufficient valid CV predictions.', ...
            CellID(i))
        continue
    end


    %% --------------------------------------------------------
    % Overall prediction errors
    % -----------------------------------------------------

    SSE_null = sum( ...
        (Yv-predNull(valid)).^2);

    SSE_P = sum( ...
        (Yv-predP(valid)).^2);

    SSE_A = sum( ...
        (Yv-predA(valid)).^2);

    SSE_J = sum( ...
        (Yv-predJ(valid)).^2);


    %% ========================================================
    % OVERALL CROSS-VALIDATED R2
    % =========================================================

    if SSE_null > eps

        R2_Plateau(i) = ...
            1 - SSE_P/SSE_null;

        R2_APs(i) = ...
            1 - SSE_A/SSE_null;

        R2_Joint(i) = ...
            1 - SSE_J/SSE_null;

    end


    %% ========================================================
    % RMSE
    % =========================================================

    RMSE_Plateau(i) = sqrt( ...
        mean((Yv-predP(valid)).^2));

    RMSE_APs(i) = sqrt( ...
        mean((Yv-predA(valid)).^2));

    RMSE_Joint(i) = sqrt( ...
        mean((Yv-predJ(valid)).^2));


    %% ========================================================
    % INCREMENTAL PREDICTIVE R2
    %
    % Do NOT interpret these biologically until the joint
    % model has been checked for stability.
    % =========================================================

    DeltaR2_Plateau_given_APs(i) = ...
        R2_Joint(i) - R2_APs(i);

    DeltaR2_APs_given_Plateau(i) = ...
        R2_Joint(i) - R2_Plateau(i);

end


%% ============================================================
% OUTPUT TABLE
% ============================================================

OUT = table( ...
    CellID, ...
    R2_Plateau, ...
    R2_APs, ...
    R2_Joint, ...
    RMSE_Plateau, ...
    RMSE_APs, ...
    RMSE_Joint, ...
    DeltaR2_Plateau_given_APs, ...
    DeltaR2_APs_given_Plateau, ...
    r_Plateau_APs, ...
    VIF, ...
    FoldR2_Plateau, ...
    FoldR2_APs, ...
    FoldR2_Joint, ...
    FoldVIF, ...
    FoldNullSSE, ...
    FoldCalciumSD, ...
    FoldPlateauTrainSD, ...
    FoldPlateauTestSD, ...
    FoldAPTrainSD, ...
    FoldAPTestSD, ...
    FoldBeta_Plateau, ...
    FoldBeta_APs);

end