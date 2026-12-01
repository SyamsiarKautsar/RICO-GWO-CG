%% ========================================================================
%  ANALISIS_KESELAMATAN_INBOUND
%  Departure-side counterpart of the arrival-window check in
%  analisis_keselamatan_poin1.m (section F).
%
%  The scheduler excludes a package before tstart_i, because it is assumed to
%  be held on the infeed conveyor. In the closed-loop simulation and in the
%  delivery figures that package is nevertheless drawn at rest at the first
%  cell of its path. This script measures how close a MOVING package ever
%  gets to a package that is still HELD at its inbound cell, so that the
%  exemption can be reported as a measured result instead of an assumption.
%
%  Reads the same Validation_Results_rev.mat as analisis_keselamatan_poin1.m
%  and writes its own CSV files. It does NOT re-run any optimizer and does
%  NOT touch any file or number produced by analisis_keselamatan_poin1.m.
%
%    0) Static check: gap between the inbound footprints themselves.
%    H) Reference model, exact continuous time (gapTahanInbound), all saved
%       schedules of one method. Seconds per scenario.
%    I) [optional] Closed-loop FSTC (simulasiFSTC_multi) for the same
%       schedules, held package vs moving packages on the 1 ms grid.
%
%  All lengths are reported in cm (1 cell = 20 cm).
% ========================================================================

clear; clc; close all;

%% ==================== SETTINGS ====================
resultFile = '';          % path to Validation_Results_rev.mat ('' = file dialog)
cellCm     = 20;          % cm per cell
method     = 'GWO-CG';    % schedules to analyse

runFSTC    = true;        % section I (a few minutes per scenario)
fstcOpts   = {'fis','sugenotype1_FTSC.fis', 'fisLUT',true, 'dt',1e-3, ...
              'tTail',1.0, 'holdBeforeStart',true, 'exitTol',0.02};
% holdBeforeStart MUST stay true here: it is what keeps the waiting package
% at rest at its inbound cell (with false it creeps forward ~3.5 cm).

%% ==================== LOAD ====================
if isempty(resultFile)
    [f, pth] = uigetfile('*.mat', 'Select Validation_Results_rev.mat');
    resultFile = fullfile(pth, f);
end
S = load(resultFile);
hasil = S.hasil;  infoAll = S.infoAll;  methodKeys = S.methodKeys;
gamma = S.safetyFactor;  nRuns = S.nRuns;  n = hasil.n;
outDir = fullfile(fileparts(resultFile), 'Poin1');
if ~exist(outDir,'dir'); mkdir(outDir); end
iM = find(strcmp(methodKeys, method), 1);
if isempty(iM); error('Method %s not found in this result file.', method); end
fprintf('Scenario %s | %d packages | gamma = %.2f | method %s | %d runs\n', ...
    S.scen, n, gamma, method, nRuns);

% margin e_i per package (cm), for reference in the printout
marginCm = zeros(n,1);
for i = 1:n
    [w,h] = dimsLocal(hasil.sizes(i), 0);
    [wm,~] = dimsLocal(hasil.sizes(i), gamma);
    marginCm(i) = cellCm*(wm - w)/2;
end

%% ==================== 0) STATIC INBOUND GEOMETRY ====================
% Schedule independent: do the inbound footprints of any two packages overlap
% if both are held at the same time?
R0 = gapTahanInbound(hasil, infoAll{1,iM}, gamma);
U = triu(true(n),1);
gH  = R0.gapHeldPhys(U);   gHM = R0.gapHeldMargin(U);
fprintf('\n[0] Inbound cells, both packages held\n');
fprintf('    min physical gap between inbound footprints = %.2f cm\n', cellCm*min(gH));
fprintf('    min margin   gap between inbound footprints = %.2f cm\n', cellCm*min(gHM));
if min(gH) <= 0
    fprintf('    WARNING: two inbound footprints overlap. Check the layout.\n');
end

%% ==================== H) REFERENCE MODEL, EXACT ====================
hr = [];
for r = 1:nRuns
    info = infoAll{r,iM};
    R = gapTahanInbound(hasil, info, gamma);
    row.Run = r;
    row.nHeld = R.nHeld;
    row.MinGapHeld_cm    = cellCm*R.minGapPhys;
    row.MinMarginGapHeld_cm = cellCm*R.minGapMargin;
    if isempty(R.critPair)
        row.HeldPkg = NaN; row.MovingPkg = NaN; row.tMin_s = NaN;
    else
        row.HeldPkg   = R.critPair(1);
        row.MovingPkg = R.critPair(2);
        row.tMin_s    = R.tMin(R.critPair(1), R.critPair(2));
    end
    row.ContactPairs   = sum(R.gapPhys(:)   <= 0);
    row.MarginViolPairs = sum(R.gapMargin(:) <= 0);
    hr = [hr; row]; %#ok<AGROW>
end
heldTable = struct2table(hr);
okRef = all(heldTable.ContactPairs == 0);
fprintf('\n[H] Reference model, exact continuous time (%d schedules)\n', nRuns);
fprintf('    worst min gap, held vs moving = %.2f cm   (run %d, P%d held / P%d moving)\n', ...
    min(heldTable.MinGapHeld_cm), ...
    heldTable.Run(find(heldTable.MinGapHeld_cm == min(heldTable.MinGapHeld_cm),1)), ...
    heldTable.HeldPkg(find(heldTable.MinGapHeld_cm == min(heldTable.MinGapHeld_cm),1)), ...
    heldTable.MovingPkg(find(heldTable.MinGapHeld_cm == min(heldTable.MinGapHeld_cm),1)));
fprintf('    runs with contact            = %d / %d\n', sum(heldTable.ContactPairs > 0), nRuns);
fprintf('    runs with margin incursion   = %d / %d\n', sum(heldTable.MarginViolPairs > 0), nRuns);
fprintf('    smallest combined margin e_i+e_j = %.2f cm\n', 2*min(marginCm));

%% ==================== I) CLOSED-LOOP FSTC ====================
fstcHeldTable = table();
if runFSTC
    dimsP = zeros(n,4); dimsM = zeros(n,4);
    for i = 1:n
        [dimsP(i,1),dimsP(i,2),dimsP(i,3),dimsP(i,4)] = dims4Local(hasil.sizes(i), 0);
        [dimsM(i,1),dimsM(i,2),dimsM(i,3),dimsM(i,4)] = dims4Local(hasil.sizes(i), gamma);
    end
    fr = [];
    for r = 1:nRuns
        info = infoAll{r,iM};
        F = simulasiFSTC_multi(hasil, info, fstcOpts{:});

        heldMask = false(n, numel(F.t));
        for i = 1:n
            heldMask(i,:) = F.t < info.tstart(i);   % still on the infeed
        end
        [gRefP, tRefP, pRef] = minHeldMoving(F.X,F.Y,F.t,heldMask,F.presRef,dimsP);
        gRefM = minHeldMoving(F.X,F.Y,F.t,heldMask,F.presRef,dimsM);
        gArrP = minHeldMoving(F.X,F.Y,F.t,heldMask,F.presArr,dimsP);
        gArrM = minHeldMoving(F.X,F.Y,F.t,heldMask,F.presArr,dimsM);

        % how far the held package actually drifts from its inbound cell
        drift = 0;
        for i = 1:n
            k = heldMask(i,:);
            if any(k)
                drift = max(drift, max(hypot(F.X(i,k) - hasil.pathX{i}(1), ...
                                             F.Y(i,k) - hasil.pathY{i}(1))));
            end
        end

        frow.Run = r;
        frow.MinActGapHeldRef_cm = cellCm*gRefP;
        frow.MinActGapHeldArr_cm = cellCm*gArrP;
        frow.MinActMarginGapRef_cm = cellCm*gRefM;
        frow.MinActMarginGapArr_cm = cellCm*gArrM;
        frow.HeldPkg   = pRef(1);
        frow.MovingPkg = pRef(2);
        frow.tMin_s    = tRefP;
        frow.HoldDrift_cm = cellCm*drift;
        frow.ContactRef = double(gRefP <= 0);
        frow.ContactArr = double(gArrP <= 0);
        frow.MarginViolRef = double(gRefM <= 0);
        fr = [fr; frow]; %#ok<AGROW>
        fprintf('  FSTC run %2d/%2d | min gap held-vs-moving ref/arr %.2f / %.2f cm | hold drift %.3f cm\n', ...
            r, nRuns, frow.MinActGapHeldRef_cm, frow.MinActGapHeldArr_cm, frow.HoldDrift_cm);
    end
    fstcHeldTable = struct2table(fr);
    fprintf('\n[I] Closed-loop FSTC, held vs moving (%s, %d schedules)\n', method, nRuns);
    fprintf('    worst min gap, scheduled window = %.2f cm | runs with contact = %d\n', ...
        min(fstcHeldTable.MinActGapHeldRef_cm), sum(fstcHeldTable.ContactRef > 0));
    fprintf('    worst min gap, until arrival    = %.2f cm | runs with contact = %d\n', ...
        min(fstcHeldTable.MinActGapHeldArr_cm), sum(fstcHeldTable.ContactArr > 0));
    fprintf('    runs with margin incursion      = %d\n', sum(fstcHeldTable.MarginViolRef > 0));
    fprintf('    max drift of a held package     = %.3f cm (should be ~0)\n', ...
        max(fstcHeldTable.HoldDrift_cm));
end

%% ==================== SAVE ====================
writetable(heldTable, fullfile(outDir,'H_InboundHold_Ref.csv'));
if ~isempty(fstcHeldTable)
    writetable(fstcHeldTable, fullfile(outDir,'I_InboundHold_FSTC.csv'));
end
save(fullfile(outDir,'InboundHold_Results.mat'), 'heldTable','fstcHeldTable', ...
     'marginCm','gamma','method');
fprintf('\nSaved to %s\n', outDir);


%% ==================== LOCAL FUNCTIONS ====================
function [gmin, tmin, pair] = minHeldMoving(X, Y, t, heldMask, moveMask, dims)
% Minimum gap over all samples at which package i is held and package j moves.
% Same gap definition as gapSampel/pairGap.
    n = size(X,1);
    gmin = inf; tmin = NaN; pair = [NaN NaN];
    for i = 1:n
        if ~any(heldMask(i,:)); continue; end
        for j = 1:n
            if j == i; continue; end
            v = heldMask(i,:) & moveMask(j,:);
            if ~any(v); continue; end
            di = dims(i,:); dj = dims(j,:);
            ai = -di(3); bi = -di(3)+di(1); aj = -dj(3); bj = -dj(3)+dj(1);
            ci = -di(4); ei = -di(4)+di(2); cj = -dj(4); ej = -dj(4)+dj(2);
            gx = max((X(j,v)+aj) - (X(i,v)+bi), (X(i,v)+ai) - (X(j,v)+bj));
            gy = max((Y(j,v)+cj) - (Y(i,v)+ei), (Y(i,v)+ci) - (Y(j,v)+ej));
            g  = max(gx, gy);
            [gv, kk] = min(g);
            if gv < gmin
                gmin = gv;
                idx = find(v); tmin = t(idx(kk));
                pair = [i j];
            end
        end
    end
    if isinf(gmin); gmin = NaN; end
end

function [w,h] = dimsLocal(sizeCode, safetyFactor)
    if sizeCode == 1
        w = 1.1; h = 1.1;
    elseif sizeCode == 3
        w = 2.1; h = 1.1;
    else
        w = 2.1; h = 2.1;
    end
    extra = safetyFactor*sqrt(w^2 + h^2);
    w = w + 2*extra; h = h + 2*extra;
end

function [w,h,ovrw,ovrh] = dims4Local(sizeCode, safetyFactor)
% Exact copy of pkgDims in gapSampel.
    if sizeCode == 1
        w = 1.1; h = 1.1; ovrw = 0.55; ovrh = 0.55;
    elseif sizeCode == 3
        w = 2.1; h = 1.1; ovrw = 1.05; ovrh = 0.55;
    else
        w = 2.1; h = 2.1; ovrw = 1.05; ovrh = 1.05;
    end
    diagv = sqrt(w^2 + h^2);
    extra = safetyFactor * diagv;
    ovrw = ovrw + extra; ovrh = ovrh + extra;
    w = w + 2*extra;     h = h + 2*extra;
end
