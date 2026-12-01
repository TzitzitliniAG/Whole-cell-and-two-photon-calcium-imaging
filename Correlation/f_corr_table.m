function T = f_corr_table(plateau,APs,nWC)
%% ============================================================
% GCaMP8m: Plateau vs AP correlation
% ============================================================
n = numel(plateau.corr_EMA);

rPlat = plateau.corr_EMA(:);
rAP   = APs.corr_EMA(:);

% Protect Fisher transform against exactly +/-1
rPlat = max(min(rPlat,0.999999),-0.999999);
rAP   = max(min(rAP,0.999999),-0.999999);
% Fisher z
zPlat = atanh(rPlat);
zAP   = atanh(rAP);

% Unique cell identification
cellID8 = "G8_" + string((1:n)');

%% ============================================================
% Recording method
% Cells 1:11   = WholeCell
% Cells 12:end = CellAttached
% ============================================================

recording = strings(n,1);

recording(1:min(nWC,n)) = "WholeCell";
if n > nWC
    recording(nWC+1:n) = "CellAttached";
end

% Long-format table: two rows per cell
T = table;

T.Z = [zPlat; zAP];
T.R = [rPlat; rAP];

T.Signal = categorical( ...
    [repmat("Plateau",n,1); ...
     repmat("APs",n,1)], ...
    {'APs','Plateau'});       % APs = reference

T.CellID = categorical( ...
    [cellID8; cellID8]);

T.Recording = categorical( ...
    [recording; recording]);
end