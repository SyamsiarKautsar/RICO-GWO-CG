%% ========================================================================
%  ANALISIS_KESELAMATAN_POIN1
%  Reviewer 1, point 1: scope of the collision-free guarantee.
%
%  Reads Validation_Results_rev.mat (from validasi_statistik_rev.m) and
%  produces, WITHOUT re-running the optimizers:
%    A) Footprints and margins per package type.
%    B) Sampling lemma: is e_i + e_j > (v_i + v_j)*dt on both axes for every
%       pair? If yes, any schedule that is margin-feasible on the dt grid is
%       physically collision-free in continuous time.
%    C) Exact continuous-time check of every saved schedule vs the discrete
%       dt verification (collisions missed by sampling, gap error).
%    D) Resampling deviation (Nt = 100 resampled path vs raw Q-learning path).
%    E) Safety budget per pair for GWO-CG: tracking error the FSTC may have
%       before a physical collision can occur.
%    F) Closed-loop FSTC (simulasiFSTC_multi) for all GWO-CG schedules:
%       tracking error, deviation from the scheduler reference, actual
%       clearance, plus a representative-run trace for the paper figure.
%    G) [optional, re-optimizes] safety-factor sweep for GWO-CG.
%
%  All lengths are reported in cm (1 cell = 20 cm).
% ========================================================================

clear; clc; close all;

%% ==================== SETTINGS ====================
resultFile = '';          % path to Validation_Results_rev.mat ('' = file dialog)
cellCm     = 20;          % cm per cell
vNom       = 40;          % cm/s at vscale = 1 (optimizer default)
vscaleMax  = 1.4;         % optimizer upper bound
dtList     = [0.01 0.005 0.001];   % sampling steps checked against the exact result

% ---- F) closed-loop FSTC for every saved schedule -----------------------
runFSTC     = true;
fstcMethod  = 'GWO-CG';
fstcOpts    = {'fis','sugenotype1_FTSC.fis', 'fisLUT',true, 'dt',1e-3, ...
               'tTail',1.0, 'holdBeforeStart',true, 'exitTol',0.02};
% holdBeforeStart = true : a package waits at rest until tstart (physical).
% holdBeforeStart = false: reproduces the original modul_rev_4w_* scripts,
%                          where the reference velocity is already non-zero
%                          before tstart (package creeps ~3.5 cm forward).

% ---- G) gamma sweep -----------------------------------------------------
runGammaSweep = true;
gammaList  = [0 0.05 0.10 0.15 0.20];
nRunsSweep = 50;

%% ==================== LOAD ====================
if isempty(resultFile)
    [f, pth] = uigetfile('*.mat', 'Select Validation_Results_rev.mat');
    resultFile = fullfile(pth, f);
end
S = load(resultFile);
hasil = S.hasil;  infoAll = S.infoAll;  methodKeys = S.methodKeys;
gamma = S.safetyFactor;  dtV = S.verificationDt;  nRuns = S.nRuns;
n = hasil.n;
outDir = fullfile(fileparts(resultFile), 'Poin1');
if ~exist(outDir,'dir'); mkdir(outDir); end
ix = @(key) find(strcmp(methodKeys, key), 1);
iCG = ix('GWO-CG');
fprintf('Scenario %s | %d packages | gamma = %.2f | dt = %.3f s\n', S.scen, n, gamma, dtV);

%% ==================== A) FOOTPRINTS AND MARGINS ====================
Package = (1:n)';
SizeCode = hasil.sizes(:);
W_cm = zeros(n,1); H_cm = zeros(n,1); Margin_cm = zeros(n,1);
for i = 1:n
    [w,h] = dims(hasil.sizes(i), 0);
    [wm,~] = dims(hasil.sizes(i), gamma);
    W_cm(i) = cellCm*w; H_cm(i) = cellCm*h;
    Margin_cm(i) = cellCm*(wm - w)/2;            % e_i = gamma * diagonal
end
footprintTable = table(Package, SizeCode, W_cm, H_cm, Margin_cm);
disp(footprintTable);

%% ==================== B) SAMPLING LEMMA ====================
% Max axis speed of package i on the reference model:
%   v_a,i = max_k |Delta a_k| * (Nt-1) * vscaleMax / Tnom_i   [cell/s]
% computed from the resampled path itself (no arc-length assumption).
Tnom = hasil.L(:)/(vNom/cellCm);
vx = zeros(n,1); vy = zeros(n,1); vEuc = zeros(n,1);
for i = 1:n
    dX = abs(diff(hasil.pathX{i}(:))); dY = abs(diff(hasil.pathY{i}(:)));
    k = (hasil.Nt - 1)*vscaleMax/Tnom(i);
    vx(i) = k*max(dX); vy(i) = k*max(dY); vEuc(i) = k*max(sqrt(dX.^2 + dY.^2));
end
e = Margin_cm/cellCm;
lemmaRows = [];
for i = 1:n-1
    for j = i+1:n
        lrow.Pair = sprintf('P%d-P%d', i, j);
        lrow.MarginSum_cm = cellCm*(e(i) + e(j));
        lrow.SampleTravelX_cm = cellCm*(vx(i) + vx(j))*dtV;
        lrow.SampleTravelY_cm = cellCm*(vy(i) + vy(j))*dtV;
        lrow.Slack_cm = lrow.MarginSum_cm - max(lrow.SampleTravelX_cm, lrow.SampleTravelY_cm);
        lemmaRows = [lemmaRows; lrow]; %#ok<AGROW>
    end
end
lemmaTable = struct2table(lemmaRows);
lemmaHolds = all(lemmaTable.Slack_cm > 0);
fprintf('\n[B] Max package speed (reference model) = %.1f cm/s\n', cellCm*max(vEuc));
fprintf('[B] Sampling lemma (e_i+e_j > (v_i+v_j)dt on both axes) holds for all pairs: %s | min slack = %.2f cm\n', ...
    tf2s(lemmaHolds), min(lemmaTable.Slack_cm));

%% ==================== C) EXACT CONTINUOUS vs DISCRETE ====================
nM = numel(methodKeys);
contRows = [];
gapErr = nan(nRuns, nM, numel(dtList));     % (sampled - exact) min gap [cm]
pairMinCG = inf(n);                         % worst exact gap per pair, GWO-CG
for m = 1:nM
    missedPhys = 0; missedMargin = 0;
    for r = 1:nRuns
        info = infoAll{r,m};
        R = cekKontinuEksak(hasil, info, gamma);
        if S.physicalOKMatrix(r,m) && ~R.physOK;  missedPhys = missedPhys + 1; end
        if S.marginOKMatrix(r,m)   && ~R.marginOK; missedMargin = missedMargin + 1; end
        for q = 1:numel(dtList)
            tt = 0:dtList(q):info.makespan;
            [X,Y] = posisiReferensi(hasil, info, tt);
            G = gapSampel(X, Y, tt, hasil.sizes, gamma);
            gapErr(r,m,q) = cellCm*(G.minGapPhys - R.minGapPhys);
        end
        if m == iCG
            gP = R.gapPhys; gP(isnan(gP)) = inf;
            pairMinCG = min(pairMinCG, gP);
        end
    end
    crow.Method = string(methodKeys{m});
    crow.DiscreteStrictOKPct = 100*mean(S.strictOKMatrix(:,m));
    crow.ContPhysOKPct   = 100*mean(S.contPhysOK(:,m));
    crow.ContMarginOKPct = 100*mean(S.contMarginOK(:,m));
    crow.MissedPhysBySampling   = missedPhys;
    crow.MissedMarginBySampling = missedMargin;
    crow.MinExactGapPhys_cm  = min(S.contGapPhysCm(:,m));
    crow.MedExactGapPhys_cm  = median(S.contGapPhysCm(:,m));
    for q = 1:numel(dtList)
        crow.(sprintf('MaxGapErr_dt%g_cm', dtList(q)*1000)) = max(gapErr(:,m,q));
    end
    contRows = [contRows; crow]; %#ok<AGROW>
end
contTable = struct2table(contRows);
fprintf('\n[C] Exact continuous-time check vs discrete verification (all saved schedules)\n');
disp(contTable);

%% ==================== D) RESAMPLING DEVIATION ====================
D = deviasiResampling(hasil);
resTable = table(D.Package, SizeCode, D.hausdorff_cm, D.syncEuc_cm, D.syncInf_cm, ...
    D.lenRatio, D.segCV, 'VariableNames', {'Package','SizeCode','Hausdorff_cm', ...
    'SyncEuc_cm','SyncInf_cm','LengthRatio','SegmentCV'});
fprintf('\n[D] Resampled (Nt=%d) vs raw Q-learning path\n', hasil.Nt);
disp(resTable);

%% ==================== E) SAFETY BUDGET (GWO-CG) ====================
% g_actual >= g_ref - (delta_i + delta_j) - (eps_i + eps_j)
% -> allowed tracking error sum per pair: g_ref,min - (delta_i + delta_j)
delta = D.syncInf_cm;
budRows = [];
for i = 1:n-1
    for j = i+1:n
        if ~isfinite(pairMinCG(i,j)); continue; end
        brow.Pair = sprintf('P%d-P%d', i, j);
        brow.Types = sprintf('%s-%s', typ(hasil.sizes(i)), typ(hasil.sizes(j)));
        brow.MinRefGap_cm = cellCm*pairMinCG(i,j);           % worst over runs
        brow.MarginSum_cm = Margin_cm(i) + Margin_cm(j);
        brow.ResampleDev_cm = delta(i) + delta(j);
        brow.AllowedTrackErrSum_cm = brow.MinRefGap_cm - brow.ResampleDev_cm;
        budRows = [budRows; brow]; %#ok<AGROW>
    end
end
budgetTable = struct2table(budRows);
budgetTable = sortrows(budgetTable, 'AllowedTrackErrSum_cm');
fprintf('\n[E] Safety budget, worst case over %d GWO-CG schedules (sorted)\n', nRuns);
disp(budgetTable(1:min(10,height(budgetTable)),:));
fprintf('    Tightest pair %s: the FSTC tracking errors (Chebyshev norm) of both packages\n', ...
    budgetTable.Pair{1});
fprintf('    must sum to < %.2f cm to guarantee no physical contact.\n', ...
    budgetTable.AllowedTrackErrSum_cm(1));

%% ==================== F) ACTUAL FSTC TRAJECTORIES ====================
% Presence on the conveyor:
%   'ref' window : tstart_i <= t <= finish_i   (same assumption as scheduler)
%   'arr' window : tstart_i <= t <= tArrive_i  (package is removed only after
%                  it ACTUALLY reaches the exit cell; covers tracking lag and
%                  shared exit cells)
fstcTable = table();
if runFSTC
    iF = ix(fstcMethod);
    fr = [];
    repRun = find(S.makespanMatrix(:,iF) == median(S.makespanMatrix(:,iF)), 1);
    if isempty(repRun)
        [~, repRun] = min(abs(S.makespanMatrix(:,iF) - median(S.makespanMatrix(:,iF))));
    end
    for r = 1:nRuns
        info = infoAll{r,iF};
        F = simulasiFSTC_multi(hasil, info, fstcOpts{:});
        [Xr, Yr] = posisiReferensi(hasil, info, F.t);

        Xa = F.X; Ya = F.Y; Xa(~F.presRef) = NaN; Ya(~F.presRef) = NaN;
        Gref = gapSampel(Xa, Ya, F.t, hasil.sizes, gamma);
        Xb = F.X; Yb = F.Y; Xb(~F.presArr) = NaN; Yb(~F.presArr) = NaN;
        Garr = gapSampel(Xb, Yb, F.t, hasil.sizes, gamma);
        Rr = cekKontinuEksak(hasil, info, gamma);

        % total deviation from the SCHEDULER reference (tracking + resampling)
        Dx = F.X - Xr; Dy = F.Y - Yr;
        devInf = max(abs(Dx), abs(Dy)); devInf(~F.presRef) = NaN;

        frow.Run = r;
        frow.MaxTrackErr_cm  = max(F.maxErr_cm);               % vs FSTC reference
        frow.MeanRMSE_cm     = mean(F.rmse_cm);
        frow.MaxRMSE_cm      = max(F.rmse_cm);
        frow.MaxDevSchedInf_cm = cellCm*max(devInf(:), [], 'omitnan');
        frow.MaxLagAtFinish_cm = max(F.lagAtFinish_cm);
        frow.MinRefGap_cm    = cellCm*Rr.minGapPhys;
        frow.MinActGapRef_cm = cellCm*Gref.minGapPhys;
        frow.MinActGapArr_cm = cellCm*Garr.minGapPhys;
        frow.ContactPairsRef = sum(sum(triu(Gref.gapPhys <= 0, 1)));
        frow.ContactPairsArr = sum(sum(triu(Garr.gapPhys <= 0, 1)));
        frow.MarginViolPairsRef = sum(sum(triu(Gref.gapMargin <= 0, 1)));
        frow.NotArrived      = sum(~isfinite(F.tArrive));
        frow.LUTMaxErr       = F.lutMaxErr;
        fr = [fr; frow]; %#ok<AGROW>

        if r == repRun
            Frep = F; GrefRep = Gref; GarrRep = Garr; infoRep = info;
        end
        fprintf('  FSTC run %2d/%2d | max err %.2f cm | min gap ref/arr %.2f / %.2f cm\n', ...
            r, nRuns, frow.MaxTrackErr_cm, frow.MinActGapRef_cm, frow.MinActGapArr_cm);
    end
    fstcTable = struct2table(fr);
    fprintf('\n[F] Closed-loop FSTC (%s, %d schedules)\n', fstcMethod, nRuns);
    fprintf('    max tracking error (worst run)   = %.2f cm | mean RMSE = %.2f cm\n', ...
        max(fstcTable.MaxTrackErr_cm), mean(fstcTable.MeanRMSE_cm));
    fprintf('    max deviation from scheduler ref = %.2f cm (Chebyshev)\n', ...
        max(fstcTable.MaxDevSchedInf_cm));
    fprintf('    min actual gap, ref window       = %.2f cm | runs with contact = %d\n', ...
        min(fstcTable.MinActGapRef_cm), sum(fstcTable.ContactPairsRef > 0));
    fprintf('    min actual gap, arrival window   = %.2f cm | runs with contact = %d\n', ...
        min(fstcTable.MinActGapArr_cm), sum(fstcTable.ContactPairsArr > 0));

    figure('Color','w','Name','Actual clearance');
    boxplot([fstcTable.MinRefGap_cm fstcTable.MinActGapRef_cm fstcTable.MinActGapArr_cm], ...
        'Labels', {'Reference (exact)','FSTC, scheduled window','FSTC, until arrival'}); hold on;
    yline(0,'r-','LineWidth',1.2);
    ylabel('Minimum physical gap over all pairs (cm)'); grid on;
    title(sprintf('%s: reference vs actual clearance (%s, %d runs)', fstcMethod, S.scen, nRuns));
    exportgraphics(gcf, fullfile(outDir,'Boxplot_ActualClearance.png'), 'Resolution', 300);

    figure('Color','w','Name','Representative run: clearance trace');
    plot(Frep.t, cellCm*GrefRep.gapPhysTrace, 'b-', 'LineWidth', 1.3); hold on;
    plot(Frep.t, cellCm*GarrRep.gapPhysTrace, 'k--', 'LineWidth', 1.1);
    yline(0,'r-','LineWidth',1.2);
    xlabel('t (s)'); ylabel('Min physical gap over all pairs (cm)'); grid on;
    legend({'scheduled window','until arrival','contact'}, 'Location','best');
    title(sprintf('Representative %s schedule (run %d, %s)', fstcMethod, repRun, S.scen));
    exportgraphics(gcf, fullfile(outDir,'ClearanceTrace_RepresentativeRun.png'), 'Resolution', 300);
    save(fullfile(outDir,'FSTC_RepresentativeRun.mat'), 'Frep','infoRep','repRun');
end

%% ==================== G) SAFETY-FACTOR SWEEP ====================
gammaTable = table();
if runGammaSweep
    gr = [];
    for gq = gammaList
        for r = 1:nRunsSweep
            tS = tic;
            [~, ~, ~, info] = gwo_conflictgraph_scheduling_avoidanceV4o2(hasil, ...
                'swarmSize', S.Npop, 'maxIter', S.Tmax, 'seed', r, ...
                'safetyFactor', gq, 'dt', S.fitnessDt, 'tCap', S.fitnessTCap, ...
                'useConflictPruning', true, 'verbose', false);
            cpu = toc(tS);
            Rg = cekKontinuEksak(hasil, info, gq);
            grow.Gamma = gq; grow.Run = r; grow.Makespan = info.makespan; grow.CPU = cpu;
            grow.PairReductionPct = info.pairReductionPct;
            grow.ContMarginOK = double(Rg.marginOK); grow.ContPhysOK = double(Rg.physOK);
            grow.MinRefGapPhys_cm = cellCm*Rg.minGapPhys;
            gr = [gr; grow]; %#ok<AGROW>
        end
        fprintf('  gamma = %.2f done\n', gq);
    end
    gammaRaw = struct2table(gr);
    gammaTable = groupsummary(gammaRaw, 'Gamma', {'mean','std','min'}, ...
        {'Makespan','CPU','PairReductionPct','MinRefGapPhys_cm'});
    feas = groupsummary(gammaRaw, 'Gamma', 'mean', {'ContMarginOK','ContPhysOK'});
    gammaTable.MarginFeasiblePct = 100*feas.mean_ContMarginOK;
    gammaTable.PhysFreePct = 100*feas.mean_ContPhysOK;
    disp(gammaTable);
    writetable(gammaRaw, fullfile(outDir,'GammaSweep_Raw.csv'));

    figure('Color','w','Name','Gamma sweep');
    yyaxis left;  errorbar(gammaTable.Gamma, gammaTable.mean_Makespan, gammaTable.std_Makespan, 'o-');
    ylabel('Makespan (s)');
    yyaxis right; plot(gammaTable.Gamma, gammaTable.min_MinRefGapPhys_cm, 's--');
    ylabel('Worst min physical gap (cm)');
    xlabel('Safety factor \gamma'); grid on;
    title(sprintf('GWO-CG safety-factor trade-off (%s)', S.scen));
    exportgraphics(gcf, fullfile(outDir,'GammaSweep.png'), 'Resolution', 300);
end

%% ==================== SAVE ====================
writetable(footprintTable, fullfile(outDir,'A_Footprints.csv'));
writetable(lemmaTable,     fullfile(outDir,'B_SamplingLemma.csv'));
writetable(contTable,      fullfile(outDir,'C_ContinuousVsDiscrete.csv'));
writetable(resTable,       fullfile(outDir,'D_ResamplingDeviation.csv'));
writetable(budgetTable,    fullfile(outDir,'E_SafetyBudget_GWOCG.csv'));
if ~isempty(fstcTable);  writetable(fstcTable,  fullfile(outDir,'F_FSTC_Actual.csv')); end
if ~isempty(gammaTable); writetable(gammaTable, fullfile(outDir,'G_GammaSweep.csv'));  end
save(fullfile(outDir,'Poin1_Results.mat'), 'footprintTable','lemmaTable','lemmaHolds', ...
    'contTable','gapErr','dtList','resTable','budgetTable','pairMinCG','fstcTable','gammaTable');
fprintf('\nSaved to %s\n', outDir);


%% ==================== LOCAL FUNCTIONS ====================
function [w,h] = dims(sizeCode, safetyFactor)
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

function s = typ(sizeCode)
    if sizeCode == 1; s = 'S'; elseif sizeCode == 3; s = 'M'; else; s = 'L'; end
end

function s = tf2s(tf)
    if tf; s = 'YES'; else; s = 'NO'; end
end
