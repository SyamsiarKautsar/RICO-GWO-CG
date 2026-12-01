%% ========================================================================
%  VALIDASI_STATISTIK_REV
%  Revised statistical validation for the RICO revision
%  (Reviewer 1 point 4, plus the data needed for Reviewer 1 point 1).
%
%  Changes w.r.t. validasi_statistik_6metode_GWO_CG.m
%    1) Every (method, run) is timed K times (default 5); the MEDIAN is the
%       reported CPU time. Method order is re-randomized for every
%       repetition and LOGGED (orderAll) for the order-effect analysis.
%    2) Single computational thread (maxNumCompThreads(1)) and the hardware /
%       software environment is recorded in env.
%    3) All main methods use the V4o3 optimizers: identical to V4o/V4o2
%       (bit-identical schedules) but the footprint/margin dimensions are
%       computed once per run, exactly as in GWO-CG. The fitness code is
%       therefore the same for every method; GWO-CG differs ONLY by the
%       candidate-pair list.
%       Three control "methods" (not part of the main ranking):
%         GWO-AA      : GWO V4o3 run a second time (A/A test). Any significant
%                       difference vs GWO is measurement bias.
%         GWO-CG-all  : GWO-CG with useConflictPruning = false (all pairs).
%                       Should be equivalent to GWO V4o3 (TOST).
%         GWO-V4o2    : the ORIGINAL GWO implementation used in the submitted
%                       manuscript (pkgMarginDims inside every evaluation).
%                       Explains the Scenario I anomaly (R_pair = 0 %, yet a
%                       significant CPU difference).
%       Decomposition (multiplicative, exact per run in log space):
%         T_GWO/T_GWOCG = (T_GWO/T_GWOCG-all) x (T_GWOCG-all/T_GWOCG)
%                          residual impl. (~1)   pure pruning effect
%    4) Schedules (info) of every run are SAVED (infoAll), so that the
%       continuous-time and FSTC analyses of point 1 need no re-optimization.
%    5) Exactness check: GWO, GWO-AA, GWO-CG and GWO-CG-all must return the
%       IDENTICAL schedule for the same seed (pruning is exact).
%    6) Exact continuous-time check (cekKontinuEksak) of every final schedule,
%       in addition to the discrete dt = 0.01 s verification.
%    7) Paired-difference tables (mean/SD/median of d, Hodges-Lehmann CI,
%       relative difference with bootstrap CI, geometric speed-up, TOST).
%
%  Required on the path: maincekTabrakanN3o (+ func_QL, interp_time,
%  cek_overlap), ga/pso/cuckoo/abc/gwo_scheduling_avoidanceV4o3,
%  gwo_conflictgraph_scheduling_avoidanceV4o3, gwo_scheduling_avoidanceV4o2
%  (control), simulasiGAo, verifikasiTabrakanMarginV2o, cekKontinuEksak,
%  analisisSelisihBerpasangan.
%
%  Runtime estimate: (#methods) x nRuns x K optimizer runs per scenario.
% ========================================================================

close all; clear; clc;

%% ==================== 0) SETTINGS ====================
scenId = 2;              % 1 = Scenario I (4 pkg) ... 4 = Scenario IV (10 pkg)

Npop  = 5;
Tmax  = 150;
nRuns = 50;              % paired independent runs (seed = run index)
K     = 5;               % repeated timings per (method, run)

% nRuns = 2;              % paired independent runs (seed = run index)
% K     = 1;               % repeated timings per (method, run)

safetyFactor   = 0.10;
fitnessDt      = 0.01;
verificationDt = 0.01;
fitnessTCap    = Inf;
gaEliteCount   = 1;

singleThread = true;
eqMarginPct  = 2;        % TOST equivalence margin [%]
nBoot        = 10000;
pathSeed     = 1;

[scen, n_paket, grid_size, inbounds, outbounds, sizes] = pilihSkenario(scenId);

%% ==================== 1) ENVIRONMENT ====================
prevThreads = NaN;
if singleThread
    try
        prevThreads = maxNumCompThreads(1);
    catch ME
        warning('maxNumCompThreads(1) failed: %s', ME.message);
    end
end
env = catatLingkungan();
fprintf('MATLAB %s | %s | threads = %d\n', env.matlabVersion, env.cpu, env.nThreads);

%% ==================== 2) METHODS ====================
mainKeys = {'GA','PSO','Cuckoo','ABC','GWO','GWO-CG'};
ctrlKeys = {'GWO-AA','GWO-CG-all','GWO-V4o2'};
methodKeys = [mainKeys ctrlKeys];
nM = numel(methodKeys);
isMain = ismember(methodKeys, mainKeys);
ix = @(key) find(strcmp(methodKeys, key), 1);

%% ==================== 3) FIXED PATH PLANNING ====================
rng(pathSeed,'twister');
fprintf('Generating fixed Q-learning paths (%s)...\n', scen);
hasil = maincekTabrakanN3o(n_paket, grid_size, inbounds, outbounds, sizes);

timeStamp = string(datetime('now','Format','yyyyMMdd_HHmmss'));
outputFolder = sprintf('ValidasiRev_Npop%d_Tmax%d_K%d_%s_%s', ...
    Npop, Tmax, K, scen, timeStamp);
if ~exist(outputFolder,'dir'); mkdir(outputFolder); end

fprintf('\nMethods (main)    : %s\n', strjoin(mainKeys, ', '));
fprintf('Methods (control) : %s\n', strjoin(ctrlKeys, ', '));
fprintf('Npop=%d Tmax=%d nRuns=%d K=%d -> %d optimizer runs\n', ...
    Npop, Tmax, nRuns, K, nM*nRuns*K);

%% ==================== 4) WARM-UP ====================
fprintf('Warm-up...\n');
for w = 1:2
    for m = 1:nM
        runOneMethod(methodKeys{m}, hasil, 9000+m, Npop, 5, ...
            safetyFactor, fitnessDt, fitnessTCap, gaEliteCount);
    end
end

%% ==================== 5) PREALLOCATION ====================
cpuAll   = nan(nRuns, nM, K);       % every repetition
orderAll = zeros(nRuns, K, nM);     % execution order per (run, repetition)
infoAll  = cell(nRuns, nM);         % final schedules (point 1 analyses)
reproOK  = true(nRuns, nM);         % identical schedule over the K repetitions

makespanMatrix = nan(nRuns,nM);
fitnessMatrix  = nan(nRuns,nM);

physicalPairsMatrix = nan(nRuns,nM);
marginPairsMatrix   = nan(nRuns,nM);
marginFramesMatrix  = nan(nRuns,nM);
physicalOKMatrix    = false(nRuns,nM);
marginOKMatrix      = false(nRuns,nM);
strictOKMatrix      = false(nRuns,nM);

contGapPhysCm   = nan(nRuns,nM);    % exact continuous min physical gap [cm]
contGapMarginCm = nan(nRuns,nM);    % exact continuous min margin gap [cm]
contPhysOK      = false(nRuns,nM);
contMarginOK    = false(nRuns,nM);

firstFeasibleMatrix = nan(nRuns,nM);
delayShiftMatrix    = nan(nRuns,nM);
shiftChangedMatrix  = false(nRuns,nM);
internalCollisionMatrix     = nan(nRuns,nM);
internalFinalMismatchMatrix = false(nRuns,nM);
graphBuildTimeMatrix        = nan(nRuns,nM);

cg = struct('nCandidatePairs',NaN,'nAllPairs',NaN,'pairReductionPct',NaN);

%% ==================== 6) MULTI-RUN ====================
fprintf('\nStarting %d paired runs x %d repetitions...\n', nRuns, K);
totalTimer = tic;

for run = 1:nRuns
    seedNow = run;

    % ---------- timed optimizer runs ----------
    for k = 1:K
        rng(500000 + 1000*run + k, 'twister');
        order = randperm(nM);
        orderAll(run,k,:) = order;

        for q = 1:nM
            m = order(q);
            tS = tic;
            [bestFitness, ~, info] = runOneMethod(methodKeys{m}, hasil, ...
                seedNow, Npop, Tmax, safetyFactor, fitnessDt, fitnessTCap, ...
                gaEliteCount);
            cpuAll(run,m,k) = toc(tS);

            if k == 1
                infoAll{run,m}       = info;
                fitnessMatrix(run,m) = bestFitness;
                makespanMatrix(run,m)= info.makespan;
            elseif ~sameSchedule(info, infoAll{run,m})
                reproOK(run,m) = false;
            end
        end
    end

    % ---------- verification (outside every timer) ----------
    for m = 1:nM
        info = infoAll{run,m};

        [X,Y,T] = simulasiGAo(hasil, info, verificationDt);
        [lapP, lapM] = verifikasiTabrakanMarginV2o(hasil, X, Y, T, ...
            safetyFactor, false);
        physicalPairsMatrix(run,m) = numel(lapP);
        marginPairsMatrix(run,m)   = numel(lapM);
        if isempty(lapM)
            marginFramesMatrix(run,m) = 0;
        else
            marginFramesMatrix(run,m) = sum([lapM.jumlahFrame]);
        end
        physicalOKMatrix(run,m) = isempty(lapP);
        marginOKMatrix(run,m)   = isempty(lapM);
        strictOKMatrix(run,m)   = isempty(lapP) && isempty(lapM);

        R = cekKontinuEksak(hasil, info, safetyFactor);
        contGapPhysCm(run,m)   = 20*R.minGapPhys;
        contGapMarginCm(run,m) = 20*R.minGapMargin;
        contPhysOK(run,m)      = R.physOK;
        contMarginOK(run,m)    = R.marginOK;

        if isfield(info,'firstFeasibleIter'); firstFeasibleMatrix(run,m) = info.firstFeasibleIter; end
        if isfield(info,'delayShift'); delayShiftMatrix(run,m) = info.delayShift; end
        if isfield(info,'delayShiftChangedCollision')
            shiftChangedMatrix(run,m) = logical(info.delayShiftChangedCollision);
        end
        if isfield(info,'collisionCount')
            internalCollisionMatrix(run,m) = info.collisionCount;
            internalFinalMismatchMatrix(run,m) = ...
                ((info.collisionCount == 0) ~= marginOKMatrix(run,m));
        end
        if isfield(info,'graphBuildTime')
            graphBuildTimeMatrix(run,m) = info.graphBuildTime;
        end
        if strcmp(methodKeys{m},'GWO-CG') && isfield(info,'nCandidatePairs')
            cg.nCandidatePairs  = info.nCandidatePairs;
            cg.nAllPairs        = info.nAllPairs;
            cg.pairReductionPct = info.pairReductionPct;
        end
    end

    el = toc(totalTimer);
    fprintf('  Run %2d/%2d done | elapsed %.1f min | ETA %.1f min\n', ...
        run, nRuns, el/60, el/run*(nRuns-run)/60);
end
totalElapsed = toc(totalTimer);

cpuMatrix = median(cpuAll, 3);      % reported CPU time per (run, method)

%% ==================== 7) EXACTNESS & REPRODUCIBILITY ====================
fprintf('\n=== EXACTNESS OF CONFLICT-GRAPH PRUNING ===\n');
exactPairs = {'GWO','GWO-CG'; 'GWO','GWO-CG-all'; 'GWO','GWO-AA'; 'GWO','GWO-V4o2'};
identical = false(nRuns, size(exactPairs,1));
for e = 1:size(exactPairs,1)
    a = ix(exactPairs{e,1}); b = ix(exactPairs{e,2});
    for r = 1:nRuns
        identical(r,e) = sameSchedule(infoAll{r,a}, infoAll{r,b});
    end
    fprintf('  %-6s vs %-11s : identical schedule in %d/%d runs | max |dMakespan| = %.3g s\n', ...
        exactPairs{e,1}, exactPairs{e,2}, sum(identical(:,e)), nRuns, ...
        max(abs(makespanMatrix(:,a) - makespanMatrix(:,b))));
end
fprintf('  Reproducible over K repetitions: %d/%d (method,run) cells\n', ...
    sum(reproOK(:)), numel(reproOK));

%% ==================== 8) DESCRIPTIVE SUMMARY ====================
withinSD = std(cpuAll, 0, 3);                         % repetition noise
Method = string(methodKeys(:));
Role   = repmat("main", nM, 1); Role(~isMain) = "control";

MeanMakespan   = mean(makespanMatrix,1)';
StdMakespan    = std(makespanMatrix,0,1)';
MedianMakespan = median(makespanMatrix,1)';
MinMakespan    = min(makespanMatrix,[],1)';
MaxMakespan    = max(makespanMatrix,[],1)';
MeanCPU        = mean(cpuMatrix,1)';
StdCPU         = std(cpuMatrix,0,1)';
MedianCPU      = median(cpuMatrix,1)';
RepeatCVPct    = 100*median(withinSD./cpuMatrix,1)';   % measurement noise
BetweenRunCVPct= 100*StdCPU./MeanCPU;                  % run-to-run spread
PhysicalOKPct  = 100*mean(physicalOKMatrix,1)';
MarginOKPct    = 100*mean(marginOKMatrix,1)';
StrictOKPct    = 100*mean(strictOKMatrix,1)';
ContPhysOKPct  = 100*mean(contPhysOK,1)';
ContMarginOKPct= 100*mean(contMarginOK,1)';
MinContGapPhysCm = min(contGapPhysCm,[],1)';
MedianFirstFeasibleIter = median(firstFeasibleMatrix,1,'omitnan')';
ReproduciblePct = 100*mean(reproOK,1)';
MeanGraphBuildMs = 1000*mean(graphBuildTimeMatrix,1,'omitnan')';

summaryTable = table(Method, Role, MeanMakespan, StdMakespan, MedianMakespan, ...
    MinMakespan, MaxMakespan, MeanCPU, StdCPU, MedianCPU, RepeatCVPct, ...
    BetweenRunCVPct, PhysicalOKPct, MarginOKPct, StrictOKPct, ContPhysOKPct, ...
    ContMarginOKPct, MinContGapPhysCm, MedianFirstFeasibleIter, ...
    ReproduciblePct, MeanGraphBuildMs);

fprintf('\n=== SUMMARY (%s, %d runs, K=%d) ===\n', scen, nRuns, K);
disp(summaryTable);
fprintf('Conflict graph: %g/%g candidate pairs | reduction %.2f %%\n', ...
    cg.nCandidatePairs, cg.nAllPairs, cg.pairReductionPct);

%% ==================== 9) FRIEDMAN / WILCOXON (main methods only) ====================
mainLabels = methodKeys(isMain);
fprintf('\n########## MAKESPAN STATISTICS ##########\n');
ujiStatistik(makespanMatrix(:,isMain), mainLabels, 'MAKESPAN (s)');
fprintf('\n########## COMPUTATION-TIME STATISTICS ##########\n');
ujiStatistik(cpuMatrix(:,isMain), mainLabels, 'COMPUTATION TIME (s)');

%% ==================== 10) PAIRED DIFFERENCES vs GWO-CG ====================
iCG = ix('GWO-CG');
others = find(isMain); others(others == iCG) = [];
rowsCPU = []; rowsMS = [];
for m = others
    lab = sprintf('%s vs GWO-CG', methodKeys{m});
    s1 = analisisSelisihBerpasangan(cpuMatrix(:,m), cpuMatrix(:,iCG), ...
        'label', lab, 'nBoot', nBoot, 'eqMarginPct', eqMarginPct);
    s2 = analisisSelisihBerpasangan(makespanMatrix(:,m), makespanMatrix(:,iCG), ...
        'label', lab, 'nBoot', nBoot, 'eqMarginPct', eqMarginPct);
    rowsCPU = [rowsCPU; s1]; %#ok<AGROW>
    rowsMS  = [rowsMS;  s2]; %#ok<AGROW>
end
pairedCPU = struct2table(rowsCPU);
pairedMakespan = struct2table(rowsMS);
fprintf('\n=== PAIRED CPU DIFFERENCES (d = method - GWO-CG, s) ===\n');
disp(pairedCPU(:, {'Comparison','MeanDiff','SDDiff','MedianDiff','HL','HL_lo','HL_hi', ...
    'RelMeanPct','Rel_lo','Rel_hi','SpeedupGeo','Speedup_lo','Speedup_hi','pWilcoxon'}));
fprintf('\n=== PAIRED MAKESPAN DIFFERENCES (d = method - GWO-CG, s) ===\n');
disp(pairedMakespan(:, {'Comparison','MeanDiff','SDDiff','MedianDiff','HL','HL_lo','HL_hi', ...
    'RelMeanPct','Rel_lo','Rel_hi','pWilcoxon','pTOST','Equivalent'}));

%% ==================== 11) ABLATION / DECOMPOSITION ====================
abl = {'A/A (GWO vs GWO-AA)',                      'GWO',        'GWO-AA';
       'Residual impl. (GWO vs GWO-CG-all)',        'GWO',        'GWO-CG-all';
       'Pure pruning (GWO-CG-all vs GWO-CG)',       'GWO-CG-all', 'GWO-CG';
       'Total, fair (GWO vs GWO-CG)',               'GWO',        'GWO-CG';
       'Old vs new GWO code (GWO-V4o2 vs GWO)',     'GWO-V4o2',   'GWO';
       'As in manuscript (GWO-V4o2 vs GWO-CG)',     'GWO-V4o2',   'GWO-CG'};
rowsAbl = [];
relAbl = nan(nRuns, size(abl,1));
for e = 1:size(abl,1)
    a = ix(abl{e,2}); b = ix(abl{e,3});
    s = analisisSelisihBerpasangan(cpuMatrix(:,a), cpuMatrix(:,b), ...
        'label', abl{e,1}, 'nBoot', nBoot, 'eqMarginPct', eqMarginPct);
    rowsAbl = [rowsAbl; s]; %#ok<AGROW>
    relAbl(:,e) = 100*(cpuMatrix(:,a) - cpuMatrix(:,b))./cpuMatrix(:,a);
end
ablationTable = struct2table(rowsAbl);
fprintf('\n=== CPU ABLATION (relative saving = 100*(A-B)/A) ===\n');
disp(ablationTable(:, {'Comparison','MeanA','MeanB','RelMeanPct','Rel_lo','Rel_hi', ...
    'SpeedupGeo','Speedup_lo','Speedup_hi','pWilcoxon','pTOST','Equivalent'}));

%% ==================== 12) ORDER EFFECT ====================
% Uses every (run, repetition): which of the two ran first?
orderPairs = {'GWO','GWO-AA'; 'GWO','GWO-CG'};
orderRows = [];
for e = 1:size(orderPairs,1)
    a = ix(orderPairs{e,1}); b = ix(orderPairs{e,2});
    relRK = []; aFirst = [];
    for r = 1:nRuns
        for k = 1:K
            ord = squeeze(orderAll(r,k,:))';
            relRK(end+1,1)  = 100*(cpuAll(r,a,k) - cpuAll(r,b,k))/cpuAll(r,a,k); %#ok<AGROW>
            aFirst(end+1,1) = find(ord == a) < find(ord == b);                    %#ok<AGROW>
        end
    end
    aFirst = logical(aFirst);
    pOrder = NaN;
    if exist('ranksum','file') == 2 && any(aFirst) && any(~aFirst)
        pOrder = ranksum(relRK(aFirst), relRK(~aFirst));
    end
    orow.Comparison = sprintf('%s vs %s', orderPairs{e,1}, orderPairs{e,2});
    orow.RelPct_AFirst = mean(relRK(aFirst));
    orow.RelPct_BFirst = mean(relRK(~aFirst));
    orow.N_AFirst = sum(aFirst);
    orow.N_BFirst = sum(~aFirst);
    orow.pRanksum = pOrder;
    orderRows = [orderRows; orow]; %#ok<AGROW>
end
orderTable = struct2table(orderRows);
fprintf('\n=== ORDER EFFECT (mean relative CPU difference by execution order) ===\n');
disp(orderTable);

%% ==================== 13) PLOTS ====================
figure('Name','Makespan','Color','w');
boxplot(makespanMatrix(:,isMain), 'Labels', mainLabels);
ylabel('Makespan (s)'); grid on;
title(sprintf('Makespan (%s, N_{pop}=%d, T_{max}=%d, %d runs)', scen, Npop, Tmax, nRuns));
exportgraphics(gcf, fullfile(outputFolder,'Boxplot_Makespan.png'), 'Resolution', 300);

figure('Name','CPU','Color','w');
boxplot(cpuMatrix(:,isMain), 'Labels', mainLabels);
ylabel('Computation time, median of K repetitions (s)'); grid on;
title(sprintf('Computation time (%s, K=%d)', scen, K));
exportgraphics(gcf, fullfile(outputFolder,'Boxplot_CPU.png'), 'Resolution', 300);

figure('Name','Ablation','Color','w');
boxplot(relAbl, 'Labels', abl(:,1), 'Orientation', 'horizontal');
xline(0, 'k--');
xlabel('Relative CPU saving per run, 100(T_A - T_B)/T_A (%)'); grid on;
title(sprintf('CPU ablation (%s)', scen));
exportgraphics(gcf, fullfile(outputFolder,'Ablation_CPU.png'), 'Resolution', 300);

figure('Name','Continuous min gap','Color','w');
boxplot(contGapPhysCm(:,isMain), 'Labels', mainLabels); hold on;
yline(0, 'r-', 'LineWidth', 1.2);
ylabel('Exact min physical gap, reference model (cm)'); grid on;
title(sprintf('Continuous-time minimum gap (%s)', scen));
exportgraphics(gcf, fullfile(outputFolder,'Boxplot_ContinuousGap.png'), 'Resolution', 300);

%% ==================== 14) SAVE ====================
writetable(summaryTable,   fullfile(outputFolder,'Summary.csv'));
writetable(pairedCPU,      fullfile(outputFolder,'Paired_CPU_vs_GWOCG.csv'));
writetable(pairedMakespan, fullfile(outputFolder,'Paired_Makespan_vs_GWOCG.csv'));
writetable(ablationTable,  fullfile(outputFolder,'Ablation_CPU.csv'));
writetable(orderTable,     fullfile(outputFolder,'Order_Effect.csv'));

rawTable = table();
rawTable.Run      = repelem((1:nRuns)', nM);
rawTable.Method   = repmat(Method, nRuns, 1);
rawTable.Makespan = reshape(makespanMatrix', [], 1);
rawTable.Fitness  = reshape(fitnessMatrix', [], 1);
rawTable.CPU_median = reshape(cpuMatrix', [], 1);
for k = 1:K
    rawTable.(sprintf('CPU_rep%d',k)) = reshape(squeeze(cpuAll(:,:,k))', [], 1);
end
rawTable.PhysicalPairs = reshape(physicalPairsMatrix', [], 1);
rawTable.MarginPairs   = reshape(marginPairsMatrix', [], 1);
rawTable.StrictOK      = reshape(strictOKMatrix', [], 1);
rawTable.ContPhysOK    = reshape(contPhysOK', [], 1);
rawTable.ContMarginOK  = reshape(contMarginOK', [], 1);
rawTable.ContGapPhys_cm   = reshape(contGapPhysCm', [], 1);
rawTable.ContGapMargin_cm = reshape(contGapMarginCm', [], 1);
rawTable.FirstFeasibleIter = reshape(firstFeasibleMatrix', [], 1);
rawTable.DelayShift    = reshape(delayShiftMatrix', [], 1);
rawTable.Reproducible  = reshape(reproOK', [], 1);
writetable(rawTable, fullfile(outputFolder,'Raw_All_Runs.csv'));

save(fullfile(outputFolder,'Validation_Results_rev.mat'), ...
    'hasil','scen','scenId','methodKeys','mainKeys','ctrlKeys','isMain', ...
    'Npop','Tmax','nRuns','K','safetyFactor','fitnessDt','verificationDt', ...
    'fitnessTCap','gaEliteCount','pathSeed','env', ...
    'cpuAll','cpuMatrix','orderAll','infoAll','reproOK','identical','exactPairs', ...
    'makespanMatrix','fitnessMatrix', ...
    'physicalPairsMatrix','marginPairsMatrix','marginFramesMatrix', ...
    'physicalOKMatrix','marginOKMatrix','strictOKMatrix', ...
    'contGapPhysCm','contGapMarginCm','contPhysOK','contMarginOK', ...
    'firstFeasibleMatrix','delayShiftMatrix','shiftChangedMatrix', ...
    'internalCollisionMatrix','internalFinalMismatchMatrix','graphBuildTimeMatrix', ...
    'summaryTable','pairedCPU','pairedMakespan','ablationTable','orderTable','cg', ...
    'totalElapsed');

if singleThread && isfinite(prevThreads)
    maxNumCompThreads(prevThreads);
end
fprintf('\nCompleted in %.1f min. Results: %s\n', totalElapsed/60, outputFolder);


%% ========================================================================
%  LOCAL FUNCTIONS
% ========================================================================
function [scen, n_paket, grid_size, inbounds, outbounds, sizes] = pilihSkenario(id)
    switch id
        case 1
            scen = 'scenI'; n_paket = 4; grid_size = [13 14];
            inbounds  = [0 7; 2 0; 8 0; 12 0];
            outbounds = [14 12; 14 12; 2 15; 2 15];
            sizes     = [3 3 1 1];
        case 2
            scen = 'scenII'; n_paket = 6; grid_size = [13 14];
            inbounds  = [0 9; 0 3; 4 0; 10 0; 14 3; 14 9];
            outbounds = [10 15; 10 15; 4 15; 10 15; 4 15; 4 15];
            sizes     = [1 1 3 3 1 1];
        case 3
            scen = 'scenIII'; n_paket = 8; grid_size = [14 15];
            inbounds  = [0 13; 0 10; 0 7; 0 4; 3 0; 6 0; 9 0; 12 0];
            outbounds = [15 13; 15 10; 15 7; 15 4; 3 16; 6 16; 9 16; 12 16];
            sizes     = [1 3 3 1 1 1 1 1];
        case 4
            scen = 'scenIV'; n_paket = 10; grid_size = [15 16];
            inbounds  = [0 13; 0 10; 0 7; 0 4; 4 0; 8 0; 12 0; 4 17; 8 17; 12 17];
            outbounds = [16 13; 16 10; 16 7; 16 4; 16 13; 16 10; 16 7; 16 4; 16 7; 16 10];
            sizes     = [1 3 3 1 1 1 1 1 1 1];
        otherwise
            error('Unknown scenario id %d', id);
    end
end


function env = catatLingkungan()
    env.matlabVersion = version;
    env.computer = computer;
    env.nThreads = maxNumCompThreads;
    env.datetime = char(datetime('now'));
    env.cpu = 'unknown';
    try
        if ispc
            [st,txt] = system('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"');
        elseif ismac
            [st,txt] = system('sysctl -n machdep.cpu.brand_string');
        else
            [st,txt] = system('lscpu | grep "Model name"');
        end
        if st == 0; env.cpu = strtrim(txt); end
    catch
    end
end


function tf = sameSchedule(a, b)
    tf = isequal([a.tstart(:); a.vscale(:)], [b.tstart(:); b.vscale(:)]);
end


function [bestFitness,history,info] = runOneMethod( ...
    methodKey,hasil,seedNow,Npop,Tmax,safetyFactor,fitnessDt,fitnessTCap,gaEliteCount)

    common = {'seed',seedNow,'safetyFactor',safetyFactor, ...
              'dt',fitnessDt,'tCap',fitnessTCap,'verbose',false};
    swarm  = {'swarmSize',Npop,'maxIter',Tmax};

    switch methodKey
        case 'GA'
            [~,bestFitness,history,info] = ga_scheduling_avoidanceV4o3(hasil, ...
                'popSize',Npop,'maxGen',Tmax,'eliteCount',gaEliteCount,common{:});
        case 'ABC'
            [~,bestFitness,history,info] = abc_scheduling_avoidanceV4o3(hasil, swarm{:}, common{:});
        case 'Cuckoo'
            [~,bestFitness,history,info] = cuckoo_scheduling_avoidanceV4o3(hasil, swarm{:}, common{:});
        case 'PSO'
            [~,bestFitness,history,info] = pso_scheduling_avoidanceV4o3(hasil, swarm{:}, common{:});
        case {'GWO','GWO-AA'}
            [~,bestFitness,history,info] = gwo_scheduling_avoidanceV4o3(hasil, swarm{:}, common{:});
        case 'GWO-V4o2'
            [~,bestFitness,history,info] = gwo_scheduling_avoidanceV4o2(hasil, swarm{:}, common{:});
        case 'GWO-CG'
            [~,bestFitness,history,info] = gwo_conflictgraph_scheduling_avoidanceV4o3(hasil, ...
                swarm{:}, common{:}, 'useConflictPruning', true);
        case 'GWO-CG-all'
            [~,bestFitness,history,info] = gwo_conflictgraph_scheduling_avoidanceV4o3(hasil, ...
                swarm{:}, common{:}, 'useConflictPruning', false);
        otherwise
            error('Unknown method: %s', methodKey);
    end
end


function ujiStatistik(dataMatrix,labels,namaMetrik)
    fprintf('Metric: %s (smaller is better)\n',namaMetrik);
    nMetode = size(dataMatrix,2);
    try
        pFriedman = friedman(dataMatrix,1,'off');
        fprintf('Friedman p-value = %.6g\n',pFriedman);
        rankMatrix = zeros(size(dataMatrix));
        for row = 1:size(dataMatrix,1)
            rankMatrix(row,:) = tiedrank(dataMatrix(row,:));
        end
        rankRata = mean(rankMatrix,1);
        fprintf('Average ranks (smaller = better):\n');
        for k = 1:nMetode
            fprintf('  %-10s : %.3f\n',labels{k},rankRata(k));
        end
        pairs = nchoosek(1:nMetode,2);
        nP = size(pairs,1);
        pv = ones(nP,1); rE = zeros(nP,1);
        for k = 1:nP
            a = dataMatrix(:,pairs(k,1)); b = dataMatrix(:,pairs(k,2)); d = a - b;
            if all(abs(d) < eps)
                pv(k) = 1; rE(k) = 0;
            else
                pv(k) = signrank(a,b);
                nz = abs(d) > eps; dn = d(nz); rr = tiedrank(abs(dn));
                Wpos = sum(rr(dn>0)); Wneg = sum(rr(dn<0));
                rE(k) = (Wpos-Wneg)/(Wpos+Wneg);
            end
        end
        % Holm step-down adjustment (uniformly more powerful than Bonferroni)
        [ps, ordP] = sort(pv);
        adj = zeros(nP,1);
        for k = 1:nP
            adj(k) = min(1, max(ps(1:k).*(nP - (1:k)' + 1)));
        end
        pHolm = zeros(nP,1); pHolm(ordP) = adj;
        fprintf('Pairwise Wilcoxon (Holm-adjusted p, alpha = 0.05)\n');
        for k = 1:nP
            fprintf('  %-10s vs %-10s : p=%-10.4g pHolm=%-10.4g sig=%s r_rb=%+.3f\n', ...
                labels{pairs(k,1)},labels{pairs(k,2)},pv(k),pHolm(k), ...
                yesNo(pHolm(k) < 0.05),rE(k));
        end
    catch ME
        warning('Statistical test failed: %s',ME.message);
    end
end


function txt = yesNo(tf)
    if tf; txt = 'YES'; else; txt = 'NO'; end
end
