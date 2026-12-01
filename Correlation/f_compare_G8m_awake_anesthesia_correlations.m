function OUT = f_compare_G8m_awake_anesthesia_correlations(T8,nAwake,nAnesth)
%COMPARE_G8M_AWAKE_ANESTHESIA_CORRELATIONS
% Test whether awake and anesthetized GCaMP8m whole-cell neurons have
% different associations between calcium activity and three predictors:
% AP count (APs), suprathreshold duration (Plateau), PP-only duration
% (PPonly). Uses within-neuron Fisher-z-transformed Pearson correlations.
%
% INPUT: T8 from f_corr_table3(PP8_SubD,AP8,PP8,N.nWC8_2,"G8_","GCaMP8m")
% Expected CellID order: 1:nAwake awake WC, then nAwake+(1:nAnesth)
% anesthetized WC; cell-attached recordings follow, and are excluded here.
%
% CALL:
%   R_state = compare_G8m_awake_anesthesia_correlations( ...
%       T8,N.nWC8,N.nWC8_IV);
%
% Methods: three-predictor LME (State x Signal), joint 2-df interaction,
% ML likelihood-ratio interaction test, group-specific contrasts, an
% awake-only versus pooled sensitivity analysis, and an exact neuron-level
% permutation test for changes in paired Fisher-z differences across state.
%
% Does NOT establish equivalence when the interaction is nonsignificant.

    required = {'R','Z','Signal','CellID','Recording'};
    assert(all(ismember(required,T8.Properties.VariableNames)), ...
        'T8 must be produced by f_corr_table3 and have R,Z,Signal,CellID,Recording.');
    assert(isscalar(nAwake) && isscalar(nAnesth) && ...
           nAwake >= 2 && nAnesth >= 2 && ...
           nAwake == fix(nAwake) && nAnesth == fix(nAnesth), ...
           'Specify integer numbers of awake and anesthetized WC neurons.');

    nWC = nAwake+nAnesth;
    awakeIDs = "G8_" + string((1:nAwake)');
    anesthIDs = "G8_" + string((nAwake+1:nWC)');
    wcIDs = [awakeIDs;anesthIDs];

    % Keep ONLY the first nWC GCaMP8m WC neurons; exclude cell-attached.
    labels = string(T8.CellID);
    T = T8(ismember(labels,wcIDs),:);
    assert(~isempty(T),'No matching G8_ whole-cell cell IDs found.');
    assert(all(string(T.Recording)=="WholeCell"), ...
        'Some selected neurons are labeled CellAttached: check ordering.');

    tID = string(T.CellID);
    state = strings(height(T),1);
    state(ismember(tID,awakeIDs)) = "Awake";
    state(ismember(tID,anesthIDs)) = "Anesthetized";
    assert(all(state~=""),'Unassigned state encountered.');
    T.State = categorical(state,{'Awake','Anesthetized'});
    T.Signal = categorical(string(T.Signal),{'APs','Plateau','PPonly'});
    T.CellID = categorical(tID);

    % Complete-neuron filtering: same 3 predictors for every analyzed cell.
    T = T(isfinite(T.R) & isfinite(T.Z) & ...
          ~isundefined(T.Signal),:);
    allIDs = unique(string(T.CellID));
    completeIDs = strings(0,1);
    for i = 1:numel(allIDs)
        s = T.Signal(string(T.CellID)==allIDs(i));
        if numel(s)==3 && numel(unique(s))==3
            completeIDs(end+1,1) = allIDs(i); %#ok<AGROW>
        else
            fprintf('Excluding incomplete neuron %s (%d valid rows).\n', ...
                allIDs(i),numel(s));
        end
    end
    T = T(ismember(string(T.CellID),completeIDs),:);
    T.CellID = categorical(string(T.CellID));
    nA = numel(unique(T.CellID(T.State=='Awake')));
    nB = numel(unique(T.CellID(T.State=='Anesthetized')));
    assert(nA >= 2 && nB >= 2, ...
        'Insufficient complete cells in one state for comparison.');
    if nA~=nAwake || nB~=nAnesth
        warning('Only %d/%d awake and %d/%d anesthetized neurons are complete.', ...
            nA,nAwake,nB,nAnesth);
    end
    assert(height(T)==3*(nA+nB),'Unexpected count after complete-cell filtering.');
    OUT.T = T;
    OUT.nAwake = nA;
    OUT.nAnesth = nB;
    fprintf('\n=== GCaMP8m WHOLE-CELL: AWAKE vs ANESTHETIZED ===\n');
    fprintf('Awake: %d/%d neurons | Anesthetized: %d/%d neurons\n', ...
        nA,nAwake,nB,nAnesth);
    fprintf('Total: %d neurons; %d Fisher-z observations.\n',nA+nB,height(T));

    % Group means on r and z scales. The inferential models use Z.
    group = ["Awake";"Anesthetized";"Pooled"];
    signals = ["APs";"Plateau";"PPonly"];
    Group = strings(9,1); Predictor = strings(9,1);
    N = nan(9,1); Mean_r=nan(9,1); Mean_z=nan(9,1);
    FisherMean_r=nan(9,1); k=0;
    for i=1:3
        for j=1:3
            k=k+1; Group(k)=group(i); Predictor(k)=signals(j);
            idxSignal = string(T.Signal)==signals(j);
            if i==3
                idxState = true(height(T),1);
            else
                idxState = string(T.State)==group(i);
            end
            z = T.Z(idxSignal & idxState);
            r = T.R(idxSignal & idxState);
            N(k)=numel(r);
            Mean_r(k)=mean(r);
            Mean_z(k)=mean(z);
            FisherMean_r(k)=tanh(Mean_z(k));
        end
    end
    OUT.correlations = table(Group,Predictor,N,Mean_r,Mean_z,FisherMean_r);
    fprintf('\nPearson correlations by predictor and state:\n');
    disp(OUT.correlations);

    % Main test: do paired differences between signals vary by state?
    OUT.full_REML = fitlme(T, ...
        'Z ~ Signal*State + (1|CellID)','FitMethod','REML');
    OUT.reduced_ML = fitlme(T, ...
        'Z ~ Signal + State + (1|CellID)','FitMethod','ML');
    OUT.full_ML = fitlme(T, ...
        'Z ~ Signal*State + (1|CellID)','FitMethod','ML');
    OUT.interaction_LRT = compare(OUT.reduced_ML,OUT.full_ML);

    coef = OUT.full_REML.Coefficients;
    names = string(coef.Name);
    p = height(coef);
    ixP  = find(names=="Signal_Plateau");
    ixPP = find(names=="Signal_PPonly");
    ixPi = find(contains(names,"Signal_Plateau") & ...
               contains(names,"State_Anesthetized"));
    ixPPi= find(contains(names,"Signal_PPonly") & ...
               contains(names,"State_Anesthetized"));
    assert(all([numel(ixP),numel(ixPP),numel(ixPi),numel(ixPPi)]==1), ...
        'Could not find expected model terms; inspect full_REML.Coefficients.');
    eP=zeros(1,p); eP(ixP)=1;
    ePP=zeros(1,p); ePP(ixPP)=1;
    dP=zeros(1,p); dP(ixPi)=1;
    dPP=zeros(1,p); dPP(ixPPi)=1;
    [OUT.interaction_Wald_p,OUT.interaction_Wald_F, ...
        OUT.interaction_Wald_df1,OUT.interaction_Wald_df2] = ...
        coefTest(OUT.full_REML,[dP;dPP]);

    % Planned contrasts: 3 within each state; 3 differences between states.
    C = [eP; ePP; ePP-eP; ...
         eP+dP; ePP+dPP; (ePP-eP)+(dPP-dP); ...
         dP; dPP; dPP-dP];
    family = [repmat("Awake",3,1); ...
              repmat("Anesthetized",3,1); ...
              repmat("State difference (Anesth - Awake)",3,1)];
    comparison = repmat(["SubD - APs";"PPonly - APs"; ...
                         "PPonly - SubD"],3,1);
    covB = OUT.full_REML.CoefficientCovariance;
    b = coef.Estimate(:);
    DeltaZ=nan(9,1); CI_Lower=nan(9,1); CI_Upper=nan(9,1);
    pValue=nan(9,1); SE=nan(9,1);
    for j=1:9
        c = C(j,:);
        DeltaZ(j)=c*b;
        SE(j)=sqrt(max(0,c*covB*c'));
        [pValue(j),~,~,df2]=coefTest(OUT.full_REML,c);
        tc=tinv(.975,df2);
        CI_Lower(j)=DeltaZ(j)-tc*SE(j);
        CI_Upper(j)=DeltaZ(j)+tc*SE(j);
    end
    p_Holm=nan(9,1);
    for ix=1:3:9
        ixRange=ix:(ix+2);
        p_Holm(ixRange)=holmThree(pValue(ixRange));
    end
    OUT.contrasts=table(family,comparison,DeltaZ,SE,CI_Lower,CI_Upper, ...
        pValue,p_Holm, 'VariableNames', ...
        {'Family','Comparison','DeltaFisherZ','SE','CI_Lower', ...
         'CI_Upper','p','p_Holm'});
    fprintf('\n=== PLANNED FISHER-z CONTRASTS (Holm within each family) ===\n');
    disp(OUT.contrasts);
    fprintf('Overall Signal x State: F(%g,%g)=%.3f, p=%.4g\n', ...
        OUT.interaction_Wald_df1,OUT.interaction_Wald_df2, ...
        OUT.interaction_Wald_F,OUT.interaction_Wald_p);
    fprintf('ML likelihood-ratio test of two interaction terms:\n');
    disp(OUT.interaction_LRT);

    % Sensitivity: compare the awake-only result to the pooled WC results.
    % A pooled-adjusted model controls for the main effect of State.
    T_awake = T(T.State=='Awake',:);
    OUT.awakeOnly_REML = fitlme(T_awake, ...
        'Z ~ Signal + (1|CellID)','FitMethod','REML');
    OUT.pooled_REML = fitlme(T, ...
        'Z ~ Signal + (1|CellID)','FitMethod','REML');
    OUT.pooled_stateAdjusted_REML = fitlme(T, ...
        'Z ~ Signal + State + (1|CellID)','FitMethod','REML');

    Models={OUT.awakeOnly_REML,OUT.pooled_REML, ...
            OUT.pooled_stateAdjusted_REML};
    Model = ["Awake only (9 expected)"; ...
             "Pooled WC (12 expected)";"Pooled + state adjustment"];
    Model=repelem(Model,3);
    Comparison=repmat(["SubD - APs";"PPonly - APs"; ...
                       "PPonly - SubD"],3,1);
    D=nan(9,1); L=nan(9,1); U=nan(9,1); PV=nan(9,1);
    q=0;
    for j=1:numel(Models)
        mdl=Models{j};
        cn=string(mdl.Coefficients.Name);
        vP=zeros(1,numel(cn));vPP=vP;
        vP(cn=="Signal_Plateau")=1;
        vPP(cn=="Signal_PPonly")=1;
        assert(nnz(vP)==1 && nnz(vPP)==1, ...
            'Missing signal coefficients in a sensitivity model.');
        contrasts=[vP;vPP;vPP-vP];
        for k=1:3
            q=q+1;
            ck=contrasts(k,:);
            D(q)=ck*mdl.Coefficients.Estimate;
            v=mdl.CoefficientCovariance;
            se=sqrt(max(0,ck*v*ck'));
            [PV(q),~,~,df2]=coefTest(mdl,ck);
            cutoff=tinv(.975,df2);
            L(q)=D(q)-cutoff*se;
            U(q)=D(q)+cutoff*se;
        end
    end
    OUT.sensitivity=table(Model,Comparison,D,L,U,PV, ...
        'VariableNames',{'Model','Comparison','DeltaFisherZ', ...
                         'CI_Lower','CI_Upper','p'});
    fprintf('\n=== SENSITIVITY: AWAKE ONLY vs POOLED G8 WC ===\n');
    disp(OUT.sensitivity);

    % Secondary assumption-light test: neuron-level paired Delta z, with
    % exact reassignment of the state labels (all nchoosek(n, nAnesth)).
    cells = unique(string(T.CellID));
    zMat = nan(numel(cells),3);
    cellState=strings(numel(cells),1);
    for i=1:numel(cells)
        idxCell = string(T.CellID)==cells(i);
        cellState(i)=string(T.State(find(idxCell,1,'first')));
        for j=1:3
            ix = idxCell & string(T.Signal)==signals(j);
            assert(nnz(ix)==1,'Each cell should have exactly one of each signal.');
            zMat(i,j)=T.Z(ix);
        end
    end
    dZ=[zMat(:,2)-zMat(:,1),zMat(:,3)-zMat(:,1), ...
        zMat(:,3)-zMat(:,2)];
    OUT.perNeuron = table(cells,cellState,zMat(:,1),zMat(:,2),zMat(:,3), ...
        dZ(:,1),dZ(:,2),dZ(:,3), ...
        'VariableNames',{'CellID','State','zAP','zSubD','zPPonly', ...
                         'SubDminusAP','PPminusAP','PPminusSubD'});
    n = size(dZ,1);
    assignments = nchoosek(1:n,nB);
    isB = cellState=="Anesthetized";
    observed = mean(dZ(isB,:),1)-mean(dZ(~isB,:),1);
    permP = nan(1,3);
    for j=1:3
        permDiff=nan(size(assignments,1),1);
        for i=1:size(assignments,1)
            ixB=false(n,1);
            ixB(assignments(i,:))=true;
            permDiff(i)=mean(dZ(ixB,j))-mean(dZ(~ixB,j));
        end
        permP(j)=mean(abs(permDiff)>=abs(observed(j))-1e-12);
    end
    OUT.permutation = table(comparison(1:3),observed(:),permP(:), ...
        'VariableNames',{'Comparison','AnesthMinusAwake','pExactTwoSided'});
    fprintf('\n=== SECONDARY EXACT NEURON-LEVEL LABEL PERMUTATION ===\n');
    fprintf('%d of %d possible anesthetized-label assignments tested.\n', ...
        size(assignments,1),nchoosek(n,nB));
    disp(OUT.permutation);
    fprintf('\nCAUTION: With only %d anesthetized neurons, nonsignificant\n',nB);
    fprintf('interactions do not prove equivalence. Interpret pooling\n');
    fprintf('using effect sizes, uncertainty, and awake-only sensitivity.\n');
end

function adj=holmThree(p)
    p=p(:);
    [sorted,order]=sort(p);
    sortedAdjusted=min(1,cummax((numel(p):-1:1)'.*sorted));
    adj=zeros(numel(p),1);
    adj(order)=sortedAdjusted;
end
