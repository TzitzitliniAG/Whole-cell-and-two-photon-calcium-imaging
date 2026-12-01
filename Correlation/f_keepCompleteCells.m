function Tout = f_keepCompleteCells(T,nExpected)
    T = T(isfinite(T.Z) & isfinite(T.R),:);
    if isempty(T)
        error('No valid correlations remain after excluding missing values.');
    end
    [allIDs,~,groupIndex] = unique(string(T.CellID));
    counts = accumarray(groupIndex,1);
    keep = (counts(groupIndex)==nExpected);
    nExcluded = sum(counts~=nExpected);
    if nExcluded>0
        fprintf('Excluded %d incomplete cells from %d-signal comparison.\n', ...
                nExcluded,nExpected);
    end
    Tout = T(keep,:);
    assert(~isempty(Tout),'There are no complete neurons for this analysis.');
end
