%% ========================================================================
%  EKSPERIMEN_A_KEPADATAN_KONFLIK
%  Reviewer 1, point 2: effect of conflict density at FIXED package count
%  and FIXED grid size.
%
%  Design
%    Grid 15 x 16 (Scenario IV), n = 8 packages, sizes = [1 3 3 1 1 1 1 1]
%    (same composition as Scenario III: two M-type, six S-type).
%    All packages travel on STRAIGHT lanes across the whole conveyor:
%      'H' lane in row r    : inbound (0,r)  -> outbound (16,r), 15 cells
%      'V' lane in column c : inbound (c,0)  -> outbound (c,17), 16 cells
%    Straight lanes have a unique shortest path, so the Q-learning paths are
%    predictable and every layout has (almost) the same path lengths. Only
%    the arrangement of the lanes changes, and with it the conflict density:
%      - an H lane and a V lane always cross        -> edge
%      - two lanes in the same or adjacent rows/cols -> edge
%      - two lanes two or more rows/cols apart      -> no edge (pruned)
%    Designed conflict graphs (M_all = 28 pairs):
%      A1 : |E| = 28  ->  R_pair =  0 %   (two shared lanes per direction)
%      A2 : |E| = 21  ->  R_pair = 25 %
%      A3 : |E| = 14  ->  R_pair = 50 %
%      A4 : |E| =  7  ->  R_pair = 75 %
%    Shared inbound/outbound lanes in A1 represent packages that arrive one
%    after another at the same station.
%
%  Methods per layout (same protocol as validasi_statistik_rev.m):
%      GWO, GWO-CG, GWO-CG-all (pruning disabled), GWO-AA (A/A control)
%  Timing : single thread, warm-up, K repetitions per run, randomized order,
%           median of K reported. Final verification outside the timer.
%
%  Required on the path (already used for validasi_statistik_rev.m):
%    maincekTabrakanN3o, func_QL, interp_time, cek_overlap,
%    gwo_scheduling_avoidanceV4o3, gwo_conflictgraph_scheduling_avoidanceV4o3,
%    simulasiGAo, verifikasiTabrakanMarginV2o, analisisSelisihBerpasangan
%
%  Runtime estimate: 4 layouts x nRuns x K x 4 methods x ~0.5 s
%                    (about 35-45 min for nRuns = 50, K = 5)
% ========================================================================

close all; clear; clc;

%% ==================== 0) SETTINGS ====================
Npop  = 5;
Tmax  = 150;
nRuns = 50;              % paired runs (seed = run index)
K     = 5;               % timed repetitions per (method, run)

safetyFactor   = 0.10;
fitnessDt      = 0.01;
verificationDt = 0.01;
fitnessTCap    = Inf;

singleThread = true;
eqMarginPct  = 2;
nBoot        = 10000;
pathSeed     = 1;

grid_size = [15 16];
sizes     = [1 3 3 1 1 1 1 1];
n_paket   = numel(sizes);

% Layout definition: one row per package, {type, row/column}
layouts = struct('name', {}, 'lanes', {}, 'Edesign', {});
layouts(1).name = 'A1'; layouts(1).Edesign = 28;
layouts(1).lanes = {'H',8; 'H',8; 'H',9; 'H',9; 'V',7; 'V',7; 'V',8; 'V',8};
layouts(2).name = 'A2'; layouts(2).Edesign = 21;
layouts(2).lanes = {'H',7; 'H',8; 'H',9; 'H',10; 'V',5; 'V',6; 'V',10; 'V',11};
layouts(3).name = 'A3'; layouts(3).Edesign = 14;
layouts(3).lanes = {'H',3; 'H',5; 'H',7; 'H',9; 'H',11; 'H',12; 'V',7; 'V',8};
layouts(4).name = 'A4'; layouts(4).Edesign = 7;
layouts(4).lanes = {'H',2; 'H',4; 'H',6; 'H',8; 'H',10; 'H',12; 'H',14; 'V',8};
nL = numel(layouts);

methodKeys = {'GWO','GWO-CG','GWO-CG-all','GWO-AA'};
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
outputFolder = sprintf('EksperimenA_Kepadatan_K%d_%s', K, timeStamp);
if ~exist(outputFolder,'dir'); mkdir(outputFolder); end
diary(fullfile(outputFolder, 'log_eksperimenA.txt'));

%% ==================== 2) PATHS AND CONFLICT GRAPHS ====================
hasilAll = cell(1,nL);
for L = 1:nL
    [inb, outb] = laneStations(layouts(L).lanes, grid_size);
    layouts(L).inbounds  = inb;
    layouts(L).outbounds = outb;
    rng(pathSeed,'twister');
    fprintf('\n===== Layout %s: Q-learning paths =====\n', layouts(L).name);
    hasilAll{L} = maincekTabrakanN3o(n_paket, grid_size, inb, outb, sizes);

    % Q-learning must return the straight lane; otherwise the design is off
    straight = true(1,n_paket);
    for i = 1:n_paket
        P = hasilAll{L}.paths{i};
        straight(i) = all(P(:,1) == P(1,1)) || all(P(:,2) == P(1,2));
    end
    layouts(L).straight = straight;
    if ~all(straight)
        warning(['Layout %s: path(s) %s are NOT straight. Re-run with another ', ...
                 'pathSeed or check func_QL.'], layouts(L).name, mat2str(find(~straight)));
    end

    % Conflict graph diagnostics (same routine as inside GWO-CG)
    [~,~,~,infoCG] = gwo_conflictgraph_scheduling_avoidanceV4o3(hasilAll{L}, ...
        'swarmSize',Npop,'maxIter',1,'seed',1,'safetyFactor',safetyFactor, ...
        'dt',fitnessDt,'tCap',fitnessTCap,'verbose',false,'useConflictPruning',true);
    layouts(L).Eactual = infoCG.nCandidatePairs;
    layouts(L).Mall    = infoCG.nAllPairs;
    layouts(L).Rpair   = infoCG.pairReductionPct;
    fprintf('Layout %s: |E| = %d/%d (designed %d), R_pair = %.2f %%, straight paths = %d/%d\n', ...
        layouts(L).name, layouts(L).Eactual, layouts(L).Mall, layouts(L).Edesign, ...
        layouts(L).Rpair, sum(straight), n_paket);
    if layouts(L).Eactual ~= layouts(L).Edesign
        warning('Layout %s: |E| differs from the design.', layouts(L).name);
    end
end
figLayouts(layouts, hasilAll, grid_size, sizes, outputFolder);

%% ==================== 3) WARM-UP ====================
fprintf('\nWarm-up...\n');
for w = 1:2
    for m = 1:nM
        runOneMethod(methodKeys{m}, hasilAll{1}, 9000+m, Npop, 5, ...
            safetyFactor, fitnessDt, fitnessTCap);
    end
end

%% ==================== 4) RUNS PER LAYOUT ====================
cpuAll    = nan(nRuns, nM, K, nL);
orderAll  = zeros(nRuns, K, nM, nL);
makespan  = nan(nRuns, nM, nL);
identical = false(nRuns, nM, nL);     % schedule identical to GWO
reproOK   = true(nRuns, nM, nL);
graphMs   = nan(nRuns, nL);
strictCG  = false(nRuns, nL);
physCG    = false(nRuns, nL);

totalTimer = tic;
for L = 1:nL
    hasil = hasilAll{L};
    infoRun = cell(nRuns, nM);
    fprintf('\n===== Layout %s (R_pair = %.2f %%) =====\n', layouts(L).name, layouts(L).Rpair);

    for run = 1:nRuns
        for k = 1:K
            rng(700000 + 10000*L + 100*run + k, 'twister');
            order = randperm(nM);
            orderAll(run,k,:,L) = order;
            for q = 1:nM
                m = order(q);
                tS = tic;
                [~, ~, info] = runOneMethod(methodKeys{m}, hasil, run, Npop, Tmax, ...
                    safetyFactor, fitnessDt, fitnessTCap);
                cpuAll(run,m,k,L) = toc(tS);
                if k == 1
                    infoRun{run,m} = info;
                    makespan(run,m,L) = info.makespan;
                elseif ~sameSchedule(info, infoRun{run,m})
                    reproOK(run,m,L) = false;
                end
            end
        end

        % ---- outside the timer ----
        for m = 1:nM
            identical(run,m,L) = sameSchedule(infoRun{run,m}, infoRun{run,ix('GWO')});
        end
        infoCG = infoRun{run, ix('GWO-CG')};
        if isfield(infoCG,'graphBuildTime'); graphMs(run,L) = 1000*infoCG.graphBuildTime; end
        [X,Y,T] = simulasiGAo(hasil, infoCG, verificationDt);
        [lapP, lapM] = verifikasiTabrakanMarginV2o(hasil, X, Y, T, safetyFactor, false);
        physCG(run,L)   = isempty(lapP);
        strictCG(run,L) = isempty(lapP) && isempty(lapM);

        if mod(run,10) == 0
            el = toc(totalTimer);
            done = (L-1)*nRuns + run;
            fprintf('  %s run %2d/%2d | elapsed %.1f min | ETA %.1f min\n', ...
                layouts(L).name, run, nRuns, el/60, el/done*(nL*nRuns-done)/60);
        end
    end
    layouts(L).infoRun = infoRun;
end
totalElapsed = toc(totalTimer);
cpuMed = squeeze(median(cpuAll, 3));          % nRuns x nM x nL

%% ==================== 5) ANALYSIS ====================
comp = {'Total (GWO vs GWO-CG)',              'GWO',        'GWO-CG';
        'Pure pruning (GWO-CG-all vs GWO-CG)','GWO-CG-all', 'GWO-CG';
        'Residual impl. (GWO vs GWO-CG-all)', 'GWO',        'GWO-CG-all';
        'A/A (GWO vs GWO-AA)',                'GWO',        'GWO-AA'};
rows = [];
for L = 1:nL
    for c = 1:size(comp,1)
        a = ix(comp{c,2}); b = ix(comp{c,3});
        s = analisisSelisihBerpasangan(cpuMed(:,a,L), cpuMed(:,b,L), ...
            'label', comp{c,1}, 'nBoot', nBoot, 'eqMarginPct', eqMarginPct);
        r.Layout        = string(layouts(L).name);
        r.Rpair         = layouts(L).Rpair;
        r.E             = layouts(L).Eactual;
        r.Comparison    = string(comp{c,1});
        r.MeanA_s       = s.MeanA;
        r.MeanB_s       = s.MeanB;
        r.RelMeanPct    = s.RelMeanPct;
        r.Rel_lo        = s.Rel_lo;
        r.Rel_hi        = s.Rel_hi;
        r.SpeedupGeo    = s.SpeedupGeo;
        r.Speedup_lo    = s.Speedup_lo;
        r.Speedup_hi    = s.Speedup_hi;
        r.pWilcoxon     = s.pWilcoxon;
        r.pTOST         = s.pTOST;
        r.Equivalent    = s.Equivalent;
        rows = [rows; r]; %#ok<AGROW>
    end
end
pairedTable = struct2table(rows);

Layout = string({layouts.name})';
Rpair  = [layouts.Rpair]';
E      = [layouts.Eactual]';
Edesign= [layouts.Edesign]';
StraightPaths = arrayfun(@(s) sum(s.straight), layouts)';
MeanPathLen_cells = cellfun(@(h) mean(h.L), hasilAll)';
MeanMakespan_s = squeeze(mean(makespan(:,ix('GWO'),:),1));
MeanCPU_GWO_s  = squeeze(mean(cpuMed(:,ix('GWO'),:),1));
MeanCPU_CG_s   = squeeze(mean(cpuMed(:,ix('GWO-CG'),:),1));
GraphBuild_ms  = mean(graphMs,1,'omitnan')';
IdenticalCG    = squeeze(sum(identical(:,ix('GWO-CG'),:),1));
IdenticalAll   = squeeze(sum(identical(:,ix('GWO-CG-all'),:),1));
ReproduciblePct= 100*squeeze(mean(mean(reproOK,1),2));
PhysicalOKPct  = 100*mean(physCG,1)';
StrictOKPct    = 100*mean(strictCG,1)';
summaryTable = table(Layout, Rpair, E, Edesign, StraightPaths, MeanPathLen_cells, ...
    MeanMakespan_s, MeanCPU_GWO_s, MeanCPU_CG_s, GraphBuild_ms, IdenticalCG, ...
    IdenticalAll, ReproduciblePct, PhysicalOKPct, StrictOKPct);

fprintf('\n=== SUMMARY, EXPERIMENT A (n = %d, grid %dx%d, %d runs, K = %d) ===\n', ...
    n_paket, grid_size(1), grid_size(2), nRuns, K);
disp(summaryTable);
fprintf('\n=== PAIRED CPU COMPARISONS (relative saving = 100*(A-B)/A) ===\n');
disp(pairedTable);

%% ==================== 6) FIGURE: saving vs R_pair ====================
figure('Name','Saving vs Rpair','Color','w'); hold on; grid on; box on;
mk = {'o-','s--'}; lab = {'Total (GWO vs GWO-CG)','Pure pruning (GWO-CG-all vs GWO-CG)'};
for c = 1:2
    sel = pairedTable.Comparison == string(comp{c,1});
    x = pairedTable.Rpair(sel); y = pairedTable.RelMeanPct(sel);
    lo = pairedTable.Rel_lo(sel); hi = pairedTable.Rel_hi(sel);
    errorbar(x, y, y-lo, hi-y, mk{c}, 'LineWidth', 1.2, 'MarkerSize', 7, ...
        'DisplayName', lab{c});
end
yline(0,'k:','HandleVisibility','off');
xlabel('Pair reduction R_{pair} (%)');
ylabel('Mean computation-time saving (%) with 95% CI');
legend('Location','northwest');
title(sprintf('n = %d, grid %d\\times%d', n_paket, grid_size(1), grid_size(2)));
exportgraphics(gcf, fullfile(outputFolder,'Saving_vs_Rpair.png'), 'Resolution', 300);
exportgraphics(gcf, fullfile(outputFolder,'Saving_vs_Rpair.pdf'), 'ContentType','vector');

%% ==================== 7) SAVE ====================
writetable(summaryTable, fullfile(outputFolder,'Summary_ExpA.csv'));
writetable(pairedTable,  fullfile(outputFolder,'Paired_ExpA.csv'));

raw = table();
for L = 1:nL
    for m = 1:nM
        t = table();
        t.Layout   = repmat(string(layouts(L).name), nRuns, 1);
        t.Rpair    = repmat(layouts(L).Rpair, nRuns, 1);
        t.Run      = (1:nRuns)';
        t.Method   = repmat(string(methodKeys{m}), nRuns, 1);
        t.Makespan = makespan(:,m,L);
        t.CPU_median = cpuMed(:,m,L);
        for k = 1:K
            t.(sprintf('CPU_rep%d',k)) = cpuAll(:,m,k,L);
        end
        t.IdenticalToGWO = identical(:,m,L);
        raw = [raw; t]; %#ok<AGROW>
    end
end
writetable(raw, fullfile(outputFolder,'Raw_ExpA.csv'));

save(fullfile(outputFolder,'EksperimenA_Results.mat'), 'layouts','hasilAll','grid_size', ...
    'sizes','methodKeys','Npop','Tmax','nRuns','K','safetyFactor','fitnessDt', ...
    'verificationDt','pathSeed','env','cpuAll','cpuMed','orderAll','makespan', ...
    'identical','reproOK','graphMs','physCG','strictCG','summaryTable','pairedTable', ...
    'totalElapsed');

if singleThread && isfinite(prevThreads)
    maxNumCompThreads(prevThreads);
end
fprintf('\nCompleted in %.1f min. Results: %s\n', totalElapsed/60, outputFolder);
diary off;


%% ========================================================================
%  LOCAL FUNCTIONS
% ========================================================================
function [inb, outb] = laneStations(lanes, grid_size)
    n = size(lanes,1);
    inb = zeros(n,2); outb = zeros(n,2);
    for i = 1:n
        k = lanes{i,2};
        switch lanes{i,1}
            case 'H'   % left -> right along row k
                if k < 2 || k > grid_size(2)-1
                    error('H lane row %d must lie in 2..%d (func_QL obstacles).', k, grid_size(2)-1);
                end
                inb(i,:)  = [0 k];
                outb(i,:) = [grid_size(1)+1 k];
            case 'V'   % bottom -> top along column k
                if k < 2 || k > grid_size(1)-1
                    error('V lane column %d must lie in 2..%d (func_QL obstacles).', k, grid_size(1)-1);
                end
                inb(i,:)  = [k 0];
                outb(i,:) = [k grid_size(2)+1];
            otherwise
                error('Unknown lane type %s', lanes{i,1});
        end
    end
end


function figLayouts(layouts, hasilAll, grid_size, sizes, outputFolder)
    figure('Name','Layouts','Color','w','Position',[100 100 1200 340]);
    cols = lines(numel(sizes));
    for L = 1:numel(layouts)
        subplot(1,numel(layouts),L); hold on; axis equal; box on;
        for gx = 0:grid_size(1); plot([gx gx],[0 grid_size(2)],'Color',[.85 .85 .85]); end
        for gy = 0:grid_size(2); plot([0 grid_size(1)],[gy gy],'Color',[.85 .85 .85]); end
        h = hasilAll{L};
        for i = 1:numel(sizes)
            P = h.paths{i} - 0.5;
            if sizes(i) == 3; lw = 3; else; lw = 1.5; end
            plot(P(:,1), P(:,2), '-', 'Color', cols(i,:), 'LineWidth', lw);
            plot(P(1,1), P(1,2), 'o', 'Color', cols(i,:), 'MarkerFaceColor', cols(i,:));
            plot(P(end,1), P(end,2), '>', 'Color', cols(i,:));
            text(P(1,1)-0.9, P(1,2), sprintf('P%d',i), 'FontSize', 7);
        end
        xlim([-1.2 grid_size(1)]); ylim([-0.5 grid_size(2)]);
        title(sprintf('%s: |E| = %d, R_{pair} = %.0f%%', layouts(L).name, ...
            layouts(L).Eactual, layouts(L).Rpair));
        set(gca,'XTick',[],'YTick',[]);
    end
    exportgraphics(gcf, fullfile(outputFolder,'Layouts_ExpA.png'), 'Resolution', 300);
    exportgraphics(gcf, fullfile(outputFolder,'Layouts_ExpA.pdf'), 'ContentType','vector');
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
        case {'GWO','GWO-AA'}
            [~,bestFitness,history,info] = gwo_scheduling_avoidanceV4o3(hasil, swarm{:}, common{:});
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
