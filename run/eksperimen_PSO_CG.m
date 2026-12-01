%% ========================================================================
%  EKSPERIMEN_PSO_CG
%  Reviewer 1, point 3: "Applying the same conflict-graph pruning to another
%  optimizer would also help distinguish the benefit of geometric screening
%  from the performance of GWO itself."
%
%  The identical static conflict graph is attached to the standard PSO
%  (pso_conflictgraph_scheduling_avoidanceV4o3). PSO-CG differs from PSO
%  ONLY in the list of pairs checked in the fitness; everything else,
%  including the random-number sequence, is unchanged. For the same seed,
%  PSO-CG must therefore return exactly the same schedule as PSO.
%
%  Methods per scenario:
%      PSO         : pso_scheduling_avoidanceV4o3 (as in the main study)
%      PSO-CG      : pso_conflictgraph_..._V4o3, pruning on
%      PSO-CG-all  : pso_conflictgraph_..._V4o3, pruning off (all pairs
%                    through the same edge loop; residual-implementation
%                    control, as GWO-CG-all for GWO-CG)
%  Scenarios: I-IV of the manuscript (same QL paths, pathSeed = 1) and,
%  optionally, layouts A1-A4 of the conflict-density experiment.
%  Timing protocol identical to validasi_statistik_rev.m: single thread,
%  warm-up, K repetitions per (method, run), randomized order, median.
%
%  Required on the path: maincekTabrakanN3o, func_QL (revised version),
%  interp_time, cek_overlap, pso_scheduling_avoidanceV4o3,
%  pso_conflictgraph_scheduling_avoidanceV4o3, simulasiGAo,
%  verifikasiTabrakanMarginV2o, analisisSelisihBerpasangan
%
%  Runtime estimate (Scenarios I-IV, nRuns = 50, K = 5): about 25-35 min.
%  With includeExpA = true: about 25 min more.
% ========================================================================

close all; clear; clc;

%% ==================== 0) SETTINGS ====================
Npop  = 5;
Tmax  = 150;
nRuns = 50;
K     = 5;

safetyFactor   = 0.10;
fitnessDt      = 0.01;
verificationDt = 0.01;
fitnessTCap    = Inf;

singleThread = true;
eqMarginPct  = 2;
nBoot        = 10000;
pathSeed     = 1;

includeExpA  = false;     % true: also run layouts A1-A4 (Experiment A)

% Expected conflict-graph sizes (manuscript, Table cg) for a sanity check
expectedE = containers.Map({'scenI','scenII','scenIII','scenIV','A1','A2','A3','A4'}, ...
                           {6, 14, 16, 28, 28, 21, 14, 7});

% GWO-CG reference values from the manuscript (Table ablation / density),
% only used for the comparison figure
gwoRef.names = {'scenI','scenII','scenIII','scenIV','A1','A2','A3','A4'};
gwoRef.total = [0.33 2.75 19.35 20.81 0.51 12.00 22.84 31.99];
gwoRef.pure  = [-0.36 2.17 18.93 20.33 -0.55 11.74 22.26 31.43];

methodKeys = {'PSO','PSO-CG','PSO-CG-all'};
nM = numel(methodKeys);
ix = @(key) find(strcmp(methodKeys, key), 1);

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

timeStamp = string(datetime('now','Format','yyyyMMdd_HHmmss'));
outputFolder = sprintf('EksperimenPSOCG_K%d_%s', K, timeStamp);
if ~exist(outputFolder,'dir'); mkdir(outputFolder); end
diary(fullfile(outputFolder, 'log_PSO_CG.txt'));

%% ==================== 2) SCENARIOS AND PATHS ====================
cases = {};
for id = 1:4
    [scen, n_paket, grid_size, inb, outb, sizes] = pilihSkenario(id);
    cases(end+1,:) = {scen, n_paket, grid_size, inb, outb, sizes}; %#ok<AGROW>
end
if includeExpA
    lanesA = { {'H',8; 'H',8; 'H',9; 'H',9; 'V',7; 'V',7; 'V',8; 'V',8}, ...
               {'H',7; 'H',8; 'H',9; 'H',10; 'V',5; 'V',6; 'V',10; 'V',11}, ...
               {'H',3; 'H',5; 'H',7; 'H',9; 'H',11; 'H',12; 'V',7; 'V',8}, ...
               {'H',2; 'H',4; 'H',6; 'H',8; 'H',10; 'H',12; 'H',14; 'V',8} };
    for a = 1:4
        [inb, outb] = laneStations(lanesA{a}, [15 16]);
        cases(end+1,:) = {sprintf('A%d',a), 8, [15 16], inb, outb, [1 3 3 1 1 1 1 1]}; %#ok<AGROW>
    end
end
nC = size(cases,1);

hasilAll = cell(1,nC);
caseE = nan(1,nC); caseMall = nan(1,nC); caseR = nan(1,nC);
for c = 1:nC
    rng(pathSeed,'twister');
    fprintf('\n===== %s: Q-learning paths =====\n', cases{c,1});
    hasilAll{c} = maincekTabrakanN3o(cases{c,2}, cases{c,3}, cases{c,4}, cases{c,5}, cases{c,6});
    [~,~,~,infoG] = pso_conflictgraph_scheduling_avoidanceV4o3(hasilAll{c}, ...
        'swarmSize',Npop,'maxIter',1,'seed',1,'safetyFactor',safetyFactor, ...
        'dt',fitnessDt,'tCap',fitnessTCap,'verbose',false,'useConflictPruning',true);
    caseE(c) = infoG.nCandidatePairs; caseMall(c) = infoG.nAllPairs; caseR(c) = infoG.pairReductionPct;
    fprintf('%s: |E| = %d/%d, R_pair = %.2f %%\n', cases{c,1}, caseE(c), caseMall(c), caseR(c));
    if isKey(expectedE, cases{c,1}) && expectedE(cases{c,1}) ~= caseE(c)
        warning(['%s: |E| = %d differs from the manuscript (%d). The QL paths are ', ...
                 'not the same as in the main study; check pathSeed and func_QL.'], ...
                 cases{c,1}, caseE(c), expectedE(cases{c,1}));
    end
end

%% ==================== 3) WARM-UP ====================
fprintf('\nWarm-up...\n');
for w = 1:2
    for m = 1:nM
        runOneMethod(methodKeys{m}, hasilAll{1}, 9000+m, Npop, 5, ...
            safetyFactor, fitnessDt, fitnessTCap);
    end
end

%% ==================== 4) RUNS ====================
cpuAll    = nan(nRuns, nM, K, nC);
orderAll  = zeros(nRuns, K, nM, nC);
makespan  = nan(nRuns, nM, nC);
identical = false(nRuns, nM, nC);
reproOK   = true(nRuns, nM, nC);
graphMs   = nan(nRuns, nC);
strictPSO = false(nRuns, nC);
physPSO   = false(nRuns, nC);

totalTimer = tic;
for c = 1:nC
    hasil = hasilAll{c};
    infoRun = cell(nRuns, nM);
    fprintf('\n===== %s (R_pair = %.2f %%) =====\n', cases{c,1}, caseR(c));
    for run = 1:nRuns
        for k = 1:K
            rng(800000 + 10000*c + 100*run + k, 'twister');
            order = randperm(nM);
            orderAll(run,k,:,c) = order;
            for q = 1:nM
                m = order(q);
                tS = tic;
                [~, ~, info] = runOneMethod(methodKeys{m}, hasil, run, Npop, Tmax, ...
                    safetyFactor, fitnessDt, fitnessTCap);
                cpuAll(run,m,k,c) = toc(tS);
                if k == 1
                    infoRun{run,m} = info;
                    makespan(run,m,c) = info.makespan;
                elseif ~sameSchedule(info, infoRun{run,m})
                    reproOK(run,m,c) = false;
                end
            end
        end
        % ---- outside the timer ----
        for m = 1:nM
            identical(run,m,c) = sameSchedule(infoRun{run,m}, infoRun{run,ix('PSO')});
        end
        infoCG = infoRun{run, ix('PSO-CG')};
        graphMs(run,c) = 1000*infoCG.graphBuildTime;
        [X,Y,T] = simulasiGAo(hasil, infoRun{run,ix('PSO')}, verificationDt);
        [lapP, lapM] = verifikasiTabrakanMarginV2o(hasil, X, Y, T, safetyFactor, false);
        physPSO(run,c)   = isempty(lapP);
        strictPSO(run,c) = isempty(lapP) && isempty(lapM);

        if mod(run,10) == 0
            el = toc(totalTimer);
            done = (c-1)*nRuns + run;
            fprintf('  %s run %2d/%2d | elapsed %.1f min | remaining (all cases) %.1f min\n', ...
                cases{c,1}, run, nRuns, el/60, el/done*(nC*nRuns-done)/60);
        end
    end
end
totalElapsed = toc(totalTimer);
cpuMed = median(cpuAll, 3);
cpuMed = reshape(cpuMed, nRuns, nM, nC);

%% ==================== 5) ANALYSIS ====================
comp = {'Total (PSO vs PSO-CG)',               'PSO',        'PSO-CG';
        'Pure pruning (PSO-CG-all vs PSO-CG)', 'PSO-CG-all', 'PSO-CG';
        'Residual impl. (PSO vs PSO-CG-all)',  'PSO',        'PSO-CG-all'};
rows = [];
for c = 1:nC
    for e = 1:size(comp,1)
        a = ix(comp{e,2}); b = ix(comp{e,3});
        s = analisisSelisihBerpasangan(cpuMed(:,a,c), cpuMed(:,b,c), ...
            'label', comp{e,1}, 'nBoot', nBoot, 'eqMarginPct', eqMarginPct);
        r.Case        = string(cases{c,1});
        r.Rpair       = caseR(c);
        r.E           = caseE(c);
        r.Mall        = caseMall(c);
        r.Comparison  = string(comp{e,1});
        r.MeanA_s     = s.MeanA;
        r.MeanB_s     = s.MeanB;
        r.RelMeanPct  = s.RelMeanPct;
        r.Rel_lo      = s.Rel_lo;
        r.Rel_hi      = s.Rel_hi;
        r.SpeedupGeo  = s.SpeedupGeo;
        r.Speedup_lo  = s.Speedup_lo;
        r.Speedup_hi  = s.Speedup_hi;
        r.pWilcoxon   = s.pWilcoxon;
        r.pTOST       = s.pTOST;
        r.Equivalent  = s.Equivalent;
        rows = [rows; r]; %#ok<AGROW>
    end
end
pairedTable = struct2table(rows);

Case = string(cases(:,1));
Rpair = caseR(:); E = caseE(:); Mall = caseMall(:);
MeanMakespan_s = reshape(mean(makespan(:,ix('PSO'),:),1), [], 1);
MeanCPU_PSO_s  = reshape(mean(cpuMed(:,ix('PSO'),:),1), [], 1);
MeanCPU_CG_s   = reshape(mean(cpuMed(:,ix('PSO-CG'),:),1), [], 1);
GraphBuild_ms  = mean(graphMs,1,'omitnan')';
IdenticalCG    = reshape(sum(identical(:,ix('PSO-CG'),:),1), [], 1);
IdenticalAll   = reshape(sum(identical(:,ix('PSO-CG-all'),:),1), [], 1);
ReproduciblePct= 100*reshape(mean(mean(reproOK,1),2), [], 1);
PhysicalOKPct  = 100*mean(physPSO,1)';
StrictOKPct    = 100*mean(strictPSO,1)';
summaryTable = table(Case, Rpair, E, Mall, MeanMakespan_s, MeanCPU_PSO_s, MeanCPU_CG_s, ...
    GraphBuild_ms, IdenticalCG, IdenticalAll, ReproduciblePct, PhysicalOKPct, StrictOKPct);

fprintf('\n=== SUMMARY, PSO vs PSO-CG (%d runs, K = %d) ===\n', nRuns, K);
disp(summaryTable);
fprintf('\n=== PAIRED CPU COMPARISONS (relative saving = 100*(A-B)/A) ===\n');
disp(pairedTable);

%% ==================== 6) FIGURE: PSO-CG vs GWO-CG saving ====================
figure('Name','PSO-CG vs GWO-CG','Color','w'); hold on; grid on; box on;
selT = pairedTable.Comparison == string(comp{1,1});
xP = pairedTable.Rpair(selT); yP = pairedTable.RelMeanPct(selT);
loP = pairedTable.Rel_lo(selT); hiP = pairedTable.Rel_hi(selT);
errorbar(xP, yP, yP-loP, hiP-yP, 'o', 'LineWidth', 1.2, 'MarkerSize', 7, ...
    'DisplayName', 'PSO vs PSO-CG (total)');
[tf, loc] = ismember(cellstr(Case), gwoRef.names);
plot(Rpair(tf), gwoRef.total(loc(tf)), 's', 'LineWidth', 1.2, 'MarkerSize', 8, ...
    'DisplayName', 'GWO vs GWO-CG (total, manuscript)');
for c = 1:nC
    text(Rpair(c)+1, yP(c), char(Case(c)), 'FontSize', 8);
end
yline(0,'k:','HandleVisibility','off');
xlabel('Pair reduction R_{pair} (%)');
ylabel('Mean computation-time saving (%) with 95% CI');
legend('Location','northwest');
exportgraphics(gcf, fullfile(outputFolder,'Saving_PSOCG_vs_GWOCG.png'), 'Resolution', 300);
exportgraphics(gcf, fullfile(outputFolder,'Saving_PSOCG_vs_GWOCG.pdf'), 'ContentType','vector');

%% ==================== 7) SAVE ====================
writetable(summaryTable, fullfile(outputFolder,'Summary_PSOCG.csv'));
writetable(pairedTable,  fullfile(outputFolder,'Paired_PSOCG.csv'));

raw = table();
for c = 1:nC
    for m = 1:nM
        t = table();
        t.Case     = repmat(string(cases{c,1}), nRuns, 1);
        t.Rpair    = repmat(caseR(c), nRuns, 1);
        t.Run      = (1:nRuns)';
        t.Method   = repmat(string(methodKeys{m}), nRuns, 1);
        t.Makespan = makespan(:,m,c);
        t.CPU_median = cpuMed(:,m,c);
        for k = 1:K
            t.(sprintf('CPU_rep%d',k)) = cpuAll(:,m,k,c);
        end
        t.IdenticalToPSO = identical(:,m,c);
        raw = [raw; t]; %#ok<AGROW>
    end
end
writetable(raw, fullfile(outputFolder,'Raw_PSOCG.csv'));

save(fullfile(outputFolder,'EksperimenPSOCG_Results.mat'), 'cases','hasilAll','caseE', ...
    'caseMall','caseR','methodKeys','Npop','Tmax','nRuns','K','safetyFactor', ...
    'fitnessDt','verificationDt','pathSeed','env','cpuAll','cpuMed','orderAll', ...
    'makespan','identical','reproOK','graphMs','physPSO','strictPSO', ...
    'summaryTable','pairedTable','totalElapsed');

if singleThread && isfinite(prevThreads)
    maxNumCompThreads(prevThreads);
end
fprintf('\nCompleted in %.1f min. Results: %s\n', totalElapsed/60, outputFolder);
diary off;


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


function [inb, outb] = laneStations(lanes, grid_size)
    n = size(lanes,1);
    inb = zeros(n,2); outb = zeros(n,2);
    for i = 1:n
        k = lanes{i,2};
        if strcmp(lanes{i,1},'H')
            inb(i,:) = [0 k];  outb(i,:) = [grid_size(1)+1 k];
        else
            inb(i,:) = [k 0];  outb(i,:) = [k grid_size(2)+1];
        end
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
    methodKey,hasil,seedNow,Npop,Tmax,safetyFactor,fitnessDt,fitnessTCap)
    common = {'seed',seedNow,'safetyFactor',safetyFactor, ...
              'dt',fitnessDt,'tCap',fitnessTCap,'verbose',false};
    swarm  = {'swarmSize',Npop,'maxIter',Tmax};
    switch methodKey
        case 'PSO'
            [~,bestFitness,history,info] = pso_scheduling_avoidanceV4o3(hasil, swarm{:}, common{:});
        case 'PSO-CG'
            [~,bestFitness,history,info] = pso_conflictgraph_scheduling_avoidanceV4o3(hasil, ...
                swarm{:}, common{:}, 'useConflictPruning', true);
        case 'PSO-CG-all'
            [~,bestFitness,history,info] = pso_conflictgraph_scheduling_avoidanceV4o3(hasil, ...
                swarm{:}, common{:}, 'useConflictPruning', false);
        otherwise
            error('Unknown method: %s', methodKey);
    end
end
