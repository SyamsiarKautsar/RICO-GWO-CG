function [bestSol, bestFitness, history, info] = pso_conflictgraph_scheduling_avoidanceV4o3(hasil, varargin)
% PSO_CONFLICTGRAPH_SCHEDULING_AVOIDANCEV4O3  (RICO revision, Reviewer 1 point 3)
% Standard PSO (pso_scheduling_avoidanceV4o3) + static conflict graph (CG).
%
% This file is pso_scheduling_avoidanceV4o3 with exactly TWO changes, made in
% the same way as gwo_conflictgraph_scheduling_avoidanceV4o3 relative to
% gwo_scheduling_avoidanceV4o3:
%   1) Before the PSO loop, a conservative swept-AABB conflict graph is built
%      once from the fixed paths (buildConflictGraph, identical routine and
%      margin as GWO-CG). Its construction time is measured (graphBuildTime)
%      and is included in the optimizer run time.
%   2) The pairwise collision loop of the fitness runs over the graph edges
%      instead of over all n(n-1)/2 pairs.
% Everything else (encoding, bounds, initialization, velocity/position update,
% inertia schedule, clamping, pbest/gbest logic, global start-delay shift,
% final re-evaluation, RNG call sequence) is unchanged. Because pruned pairs
% cannot collide, every fitness value is identical, so PSO-CG returns the SAME
% schedule as PSO for the same seed.
%   'useConflictPruning', false  -> all pairs through the same edge loop
%                                   (PSO-CG-all control).
% V4o3 (RICO revision): identical to the previous version EXCEPT that the
% footprint+margin dimensions are computed ONCE per run (p.dimsAll) instead
% of calling pkgMarginDims inside every fitness evaluation. The values, and
% therefore every fitness value and the whole search trajectory, are
% bit-identical to the previous version; only the per-evaluation overhead is
% removed so that all optimizers share the same fitness implementation as
% gwo_conflictgraph_scheduling_avoidanceV4o3 (fair CPU comparison).
% PSO_SCHEDULING_AVOIDANCE  Particle Swarm Optimization untuk menentukan
% waktu mulai (start delay) dan skala kecepatan tiap paket agar tidak ada
% tabrakan antar SEMUA pasangan paket, sambil meminimalkan makespan.
%
% Encoding kromosom/partikel, model pergerakan paket, dan fungsi fitness
% IDENTIK dengan ga_scheduling_avoidance.m (sama-sama memakai
% cek_overlap_margin.m dgn parameter safetyFactor) -- supaya hasil GA dan
% PSO bisa dibandingkan apple-to-apple pada kasus yang sama.
%
% MODEL PERGERAKAN per paket i (sama seperti ga_scheduling_avoidance.m):
%   - Sebelum t = tstart_i        : paket belum ada di grid (NaN)
%   - tstart_i <= t <= finish_i   : posisi = interpolasi arc-length path
%                                   pada fraksi s = (t-tstart_i)*vscale_i/Tnom_i
%   - Setelah t = finish_i        : paket sudah keluar grid (NaN)
%   dengan Tnom_i = L_i / v_ref, v_ref = vNom/cellSize = 2 cell/s (V4b).
%
% INPUT
%   hasil    : struct keluaran maincekTabrakanN.m (butuh .n, .Nt, .L,
%              .sizes, .pathX, .pathY)
%   varargin : pasangan nama-nilai utk override parameter PSO, contoh:
%              pso_scheduling_avoidance(hasil, 'maxIter', 200, 'swarmSize', 80)
%       swarmSize        jumlah partikel (default 60)
%       maxIter          jumlah iterasi (default 150)
%       tstartMax        batas atas delay start, detik (default 8)
%       vscaleMin/Max    batas skala kecepatan (default 0.3 / 1.4,
%                        DITURUNKAN dari data empiris: v_ref=40 cm/s
%                        (vscale=1), vscaleMax=1.4 (~57 cm/s) adalah
%                        batas tervalidasi dari uji RMSE tracking FPDTC
%                        pada Tf=6s, path terpanjang 3.42 m)
%       vNom             kecepatan nominal @ vscale=1, cm/s (default 40)
%       cellSize         ukuran sel FOCC, cm (default 20)
%                        -> Tnom_i = L_i[cm]/vNom (menggantikan TfNomMax)
%       dt               langkah waktu simulasi utk evaluasi fitness,
%                        detik (default 0.01; tervalidasi pada studi resolusi waktu)
%       tCap             batas atas waktu simulasi evaluasi, detik.
%                        Default Inf agar seluruh makespan selalu diperiksa;
%                        finite cap hanya untuk eksperimen khusus.
%       wMax, wMin       inertia weight awal & akhir, menurun linear
%                        sepanjang iterasi (default 0.9 / 0.4)
%       c1               koefisien kognitif (tarikan ke pbest sendiri),
%                        default 1.5
%       c2               koefisien sosial (tarikan ke gbest kawanan),
%                        default 1.5
%       vClampFrac       batas kecepatan partikel, sbg fraksi dari lebar
%                        rentang tiap variabel (default 0.2)
%       wCollision       bobot penalti per instance overlap (default 1000)
%       wMakespan        bobot makespan pada fitness (default 1)
%       safetyFactor     margin aman ekstra (lihat cek_overlap_margin.m),
%                        default 0.10
%       seed             seed RNG (opsional, utk reproducibility)
%       verbose          true/false untuk menampilkan/menonaktifkan semua fprintf (default true)
%
% OUTPUT
%   bestSol     : vector 1x(2n) posisi partikel terbaik [tstart vscale]
%   bestFitness : nilai fitness terbaik (makin kecil makin baik)
%   history     : vector 1xmaxIter, fitness gbest tiap iterasi
%   info        : struct .tstart, .vscale, .Tnom, .finish, .makespan --
%                 format SAMA dgn keluaran ga_scheduling_avoidance.m,
%                 jadi bisa langsung dipakai simulasiGA.m & animasiDTTS.m

    p = defaultParams();
    if ~isempty(varargin)
        for k = 1:2:numel(varargin)
            p.(varargin{k}) = varargin{k+1};
        end
    end
    if ~isempty(p.seed); rng(p.seed); end

    if ~(isscalar(p.dt) && isfinite(p.dt) && p.dt > 0)
        error('Parameter dt harus skalar positif dan finite.');
    end
    if ~(isscalar(p.tCap) && p.tCap > 0)
        error('Parameter tCap harus skalar positif (boleh Inf).');
    end

    n  = hasil.n;
    sGrid = linspace(0,1,hasil.Nt);

    L    = hasil.L(:)';
    % PERBAIKAN (V4b): Tnom diikat ke kecepatan nominal vNom = 40 cm/s.
    % Versi lama vref = max(L)/TfNomMax (8.55 s tetap) membuat kecepatan
    % nominal berubah tiap skenario (path terpanjang selalu 8.55 s).
    %   vref [cell/s] = vNom/cellSize = 40/20 = 2 cell/s
    %   Tnom_i [s]    = L_i[cell]/vref = L_i[cm]/40
    if isfield(p,'TfNomMax')
        warning(['Parameter TfNomMax sudah tidak dipakai (V4b). Tnom dihitung dari ', ...
                 'vNom (%.1f cm/s) dan cellSize (%.1f cm).'], p.vNom, p.cellSize);
    end
    vref = p.vNom / p.cellSize;      % [cell/s]
    Tnom = L / vref;                 % durasi nominal tiap paket @ vscale=1 [s]

    nGenes = 2*n;

    % V4o3: footprint + safety-margin dimensions computed once per run.
    p.dimsAll = zeros(n,4);
    for ii = 1:n
        [p.dimsAll(ii,1), p.dimsAll(ii,2), p.dimsAll(ii,3), p.dimsAll(ii,4)] = ...
            pkgMarginDims(hasil.sizes(ii), p.safetyFactor);
    end

    % CG: static conflict graph, built once (no random numbers are drawn).
    tGraph = tic;
    graphData = buildConflictGraph(hasil, p.safetyFactor, p.useConflictPruning);
    graphBuildTime = toc(tGraph);
    p.pairs = graphData.pairs;
    lb = [zeros(1,n),            p.vscaleMin*ones(1,n)];
    ub = [p.tstartMax*ones(1,n), p.vscaleMax*ones(1,n)];
    rangeLU = ub - lb;
    vmax = p.vClampFrac * rangeLU;

    % ---- inisialisasi partikel ----
    X = lb + rand(p.swarmSize, nGenes).*rangeLU;      % posisi
    V = (-vmax + 2*rand(p.swarmSize, nGenes).*vmax);   % kecepatan awal acak

    fitX = zeros(p.swarmSize,1);
    collisionX = zeros(p.swarmSize,1);

    for k = 1:p.swarmSize
        [fitX(k), collisionX(k)] = ...
            hitungFitness(X(k,:), hasil, Tnom, sGrid, p);
    end

    Pbest          = X;
    fitPbest       = fitX;
    collisionPbest = collisionX;

    [fitGbest, idxG] = min(fitPbest);
    Gbest = Pbest(idxG,:);
    collGbest = collisionPbest(idxG);

    % Iterasi pertama ketika optimizer menghasilkan minimal satu kandidat
    % tanpa pelanggaran safety-margin internal. Iterasi 0 = swarm awal.
    if any(collisionX == 0)
        firstFeasibleIter = 0;
    else
        firstFeasibleIter = NaN;
    end

    history = zeros(1,p.maxIter);
    if p.verbose
        fprintf('=== Menjalankan PSO Scheduling (%d partikel x %d iterasi) ===\n', ...
            p.swarmSize, p.maxIter);
    end

    for iter = 1:p.maxIter
        w = p.wMax - (p.wMax-p.wMin)*(iter-1)/max(1,p.maxIter-1);

        r1 = rand(p.swarmSize, nGenes);
        r2 = rand(p.swarmSize, nGenes);
        V = w*V + p.c1*r1.*(Pbest-X) + p.c2*r2.*(Gbest-X);
        V = max(min(V, vmax), -vmax);

        X = X + V;
        X = max(min(X, ub), lb);

        for k = 1:p.swarmSize
            [fitX(k), collisionX(k)] = ...
                hitungFitness(X(k,:), hasil, Tnom, sGrid, p);

            if fitX(k) < fitPbest(k)
                fitPbest(k) = fitX(k);
                Pbest(k,:)  = X(k,:);
                collisionPbest(k) = collisionX(k);
            end
        end

        % Catat iterasi PERTAMA saat swarm menghasilkan kandidat feasible.
        if isnan(firstFeasibleIter) && any(collisionX == 0)
            firstFeasibleIter = iter;
        end

        [bestNow, idxG] = min(fitPbest);
        if bestNow < fitGbest
            fitGbest = bestNow;
            Gbest = Pbest(idxG,:);
            collGbest = collisionPbest(idxG);
        end

        history(iter) = fitGbest;
        if mod(iter,10) == 0 || iter == 1 || iter == p.maxIter
            % fprintf('  Iter %4d/%4d | best fitness = %.3f\n', iter, p.maxIter, fitGbest);
        end
    end

    bestSol     = Gbest;
    bestFitness = fitGbest;

    info.tstart   = bestSol(1:n);
    info.vscale   = bestSol(n+1:2*n);
    info.Tnom     = Tnom;
    info.finish   = info.tstart + Tnom./info.vscale;
    info.makespan = max(info.finish);

    % ================================================================
    % PERGESERAN GLOBAL DELAY START (post-processing, selalu aman)
    % ================================================================
    % Posisi tiap paket hanya bergantung pada waktu RELATIF terhadap
    % tstart_i miliknya sendiri (lihat hitungFitness: sFrac dihitung dari
    % (tVec-tstart(i))). Karena itu, menggeser SEMUA tstart_i dengan
    % konstanta yang sama TIDAK mengubah selisih waktu antar paket sama
    % sekali -> status tabrakan (collisionCount) identik -- tetapi
    % makespan turun tepat sebesar pergeserannya. Shift ini juga selalu
    % feasible terhadap bound [0, tstartMax] karena hanya mengurangi.
    % Jadi kalau delay start terkecil belum 0, itu murni solusi yang
    % belum konvergen sempurna, dan pergeseran ini selalu memperbaiki
    % (atau minimal tidak memperburuk) fitness akhir.
    % Simpan collision count solusi terbaik SEBELUM global delay shift.
    collisionCountBeforeShift = collGbest;

    info.delayShift = min(info.tstart);
    if info.delayShift > 0
        info.tstart   = info.tstart - info.delayShift;
        info.finish   = info.tstart + Tnom./info.vscale;
        info.makespan = max(info.finish);
        bestSol(1:n)  = info.tstart;

        if p.verbose
            fprintf(['Pergeseran global delay start diterapkan: -%.3f s ', ...
                '(earliest tstart dinormalisasi menjadi 0 s).\n'], ...
                info.delayShift);
        end
    end

    % Evaluasi final eksplisit SETELAH delayShift.
    [bestFitness, finalCollisionCount] = ...
        hitungFitness(bestSol, hasil, Tnom, sGrid, p);

    info.method = 'PSO+CG';
    info.conflictPairs = graphData.pairs;
    info.conflictDegree = graphData.degree;
    info.nCandidatePairs = graphData.nCandidatePairs;
    info.nAllPairs = graphData.nAllPairs;
    info.pairReductionPct = graphData.pairReductionPct;
    info.useConflictPruning = p.useConflictPruning;
    info.graphBuildTime = graphBuildTime;
    info.dtFitness = p.dt;
    info.safetyFactor = p.safetyFactor;
    info.tCap = p.tCap;

    % Diagnostik feasibility internal.
    info.firstFeasibleIter = firstFeasibleIter;
    info.collisionCountBeforeShift = collisionCountBeforeShift;
    info.collisionCount = finalCollisionCount;
    info.internalMarginSamples = finalCollisionCount;
    info.internalMarginFeasible = (finalCollisionCount == 0);
    info.delayShiftChangedCollision = ...
        (finalCollisionCount ~= collisionCountBeforeShift);

    if p.verbose
        fprintf('\n=== Hasil PSO Scheduling ===\n');
        fprintf('%-6s %-10s %-10s %-10s\n', 'Paket','tstart(s)','vscale','finish(s)');
        for i = 1:n
            fprintf('P%-5d %-10.3f %-10.3f %-10.3f\n', i, info.tstart(i), info.vscale(i), info.finish(i));
        end
        fprintf('Makespan (waktu selesai paket terakhir) = %.3f s\n', info.makespan);
        fprintf('Fitness terbaik = %.3f  (0 = tanpa penalti tabrakan sama sekali)\n', bestFitness);
        fprintf('First feasible iteration = %g\n', info.firstFeasibleIter);
        fprintf('Internal collision samples: before shift = %d, after shift = %d\n', ...
            info.collisionCountBeforeShift, info.collisionCount);
    end
end

function p = defaultParams()
    p.swarmSize      = 60;
    p.maxIter        = 150;
    p.tstartMax      = 8;
    % --- Batas kecepatan & durasi nominal, DITURUNKAN DARI DATA EMPIRIS ---
    % (bukan angka bebas): v_ref=40 cm/s = kecepatan operasi real/tipikal
    % (dijadikan acuan vscale=1). vscaleMax=1.4 (~57 cm/s) adalah batas
    % TERVALIDASI dari pengujian RMSE tracking FPDTC (Tf<6s -> RMSE
    % membesar, Tf=6s pada path terpanjang 3.42 m -> 57 cm/s masih aman).
    % Tnom_i = L_i/v_ref (V4b; TfNomMax=8.55 s tidak dipakai lagi).
    p.vscaleMin      = 0.3;   % ~12 cm/s, ruang utk fase menunggu/lambat
    p.vscaleMax      = 1.4;   % ~57 cm/s, batas atas tervalidasi (Tf=6s)
    p.vNom           = 40;     % kecepatan nominal @ vscale=1 [cm/s]
    p.cellSize       = 20;     % ukuran sel FOCC [cm]
    p.dt             = 0.01;  % fitness-evaluation time resolution [s]
    p.tCap           = Inf;   % jangan memotong pengecekan sebelum makespan selesai
    p.wMax           = 0.9;
    p.wMin           = 0.4;
    p.c1             = 1.5;
    p.c2             = 1.5;
    p.vClampFrac     = 0.2;
    p.wCollision     = 1000;
    p.wMakespan      = 1;
    p.safetyFactor   = 0.10;
    p.verbose        = true;   % true: tampilkan fprintf, false: silent/benchmark
    p.seed           = [];
    p.useConflictPruning = true;
end

function [fit, collisionCount, makespan] = hitungFitness(chrom, hasil, Tnom, sGrid, p)
% VERSI TERVEKTORKAN (bukan loop per-titik-waktu) -- matematis identik
% dgn cek_overlap_margin.m, tapi interp1 & pengecekan overlap dipanggil
% per-VEKTOR (bukan per-scalar-waktu), memangkas ribuan pemanggilan
% fungsi kecil menjadi segelintir operasi array. Ini penyumbang speedup
% terbesar (jauh lebih berpengaruh drpd sekadar mengecilkan
% popSize/swarmSize/maxGen/maxIter).
    n = hasil.n;
    tstart = chrom(1:n);
    vscale = chrom(n+1:2*n);
    finish = tstart + Tnom./vscale;
    makespan = max(finish);

    tVec = 0:p.dt:min(p.tCap, makespan);
    nT = numel(tVec);

    % ---- posisi tiap paket: 1 panggilan interp1 (vektor) per paket ----
    X = nan(n,nT); Y = nan(n,nT);
    for i = 1:n
        mask = (tVec >= tstart(i)) & (tVec <= finish(i));
        if any(mask)
            sFrac = zeros(1,nT);
            sFrac(mask) = (tVec(mask)-tstart(i))*vscale(i)/Tnom(i);
            sFrac = min(max(sFrac,0),1);
            xAll = interp1(sGrid, hasil.pathX{i}, sFrac, 'linear');
            yAll = interp1(sGrid, hasil.pathY{i}, sFrac, 'linear');
            X(i,mask) = xAll(mask);
            Y(i,mask) = yAll(mask);
        end
    end

    % ---- overlap only for conflict-graph pairs (CG) ----
    collisionCount = 0;
    pairs = p.pairs;
    for e = 1:size(pairs,1)
        i = pairs(e,1); j = pairs(e,2);
        wi = p.dimsAll(i,1); hi = p.dimsAll(i,2); ovrwi = p.dimsAll(i,3); ovrhi = p.dimsAll(i,4);
        wj = p.dimsAll(j,1); hj = p.dimsAll(j,2); ovrwj = p.dimsAll(j,3); ovrhj = p.dimsAll(j,4);

        validMask = ~isnan(X(i,:)) & ~isnan(X(j,:));
        xs = max(X(i,:)-ovrwi, X(j,:)-ovrwj);
        xe = min(X(i,:)-ovrwi+wi, X(j,:)-ovrwj+wj);
        ys = max(Y(i,:)-ovrhi, Y(j,:)-ovrhj);
        ye = min(Y(i,:)-ovrhi+hi, Y(j,:)-ovrhj+hj);

        collideMask = validMask & (xe-xs >= 0) & (ye-ys >= 0);
        collisionCount = collisionCount + sum(collideMask);
    end

    fit = p.wCollision*collisionCount + p.wMakespan*makespan;
end

function [w,h,ovrw,ovrh] = pkgMarginDims(sizeCode, safetyFactor)
% Replikasi PERSIS logika cek_overlap_margin.m, dipanggil 1x per pasangan
% (bukan per titik waktu) karena hasilnya konstan sepanjang waktu.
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


%% ========================================================================
% STATIC CONFLICT GRAPH (identical to gwo_conflictgraph_scheduling_avoidanceV4o3)
% =========================================================================
function graphData = buildConflictGraph(hasil, safetyFactor, useConflictPruning)

    n = hasil.n;

    % Package dimensions including SAME safety margin as fitness.
    dims = zeros(n,4);
    for i = 1:n
        [dims(i,1), dims(i,2), dims(i,3), dims(i,4)] = ...
            pkgMarginDims(hasil.sizes(i), safetyFactor);
    end

    allPairs = nchoosek(1:n,2);
    keep = true(size(allPairs,1),1);

    if useConflictPruning
        for e = 1:size(allPairs,1)
            i = allPairs(e,1);
            j = allPairs(e,2);

            keep(e) = sweptPathsMayOverlap( ...
                hasil.pathX{i}, hasil.pathY{i}, dims(i,:), ...
                hasil.pathX{j}, hasil.pathY{j}, dims(j,:));
        end
    end

    pairs = allPairs(keep,:);

    % Degree is diagnostic ONLY. It never changes the GWO search update.
    degree = zeros(1,n);
    for e = 1:size(pairs,1)
        degree(pairs(e,1)) = degree(pairs(e,1)) + 1;
        degree(pairs(e,2)) = degree(pairs(e,2)) + 1;
    end

    if max(degree) > 0
        rho = degree/max(degree);
    else
        rho = zeros(1,n);
    end

    nAll = size(allPairs,1);
    nCand = size(pairs,1);

    if nAll > 0
        reduction = 100*(1-nCand/nAll);
    else
        reduction = 0;
    end

    graphData.pairs = pairs;
    graphData.degree = degree;
    graphData.rho = rho;
    graphData.dims = dims;
    graphData.nAllPairs = nAll;
    graphData.nCandidatePairs = nCand;
    graphData.pairReductionPct = reduction;
end


%% ========================================================================
% CONSERVATIVE PATH-PAIR SCREENING
% =========================================================================
function tf = sweptPathsMayOverlap(xi, yi, dimi, xj, yj, dimj)

    xi = xi(:); yi = yi(:);
    xj = xj(:); yj = yj(:);

    validI = isfinite(xi) & isfinite(yi);
    validJ = isfinite(xj) & isfinite(yj);

    xi = xi(validI); yi = yi(validI);
    xj = xj(validJ); yj = yj(validJ);

    if isempty(xi) || isempty(xj)
        tf = false;
        return;
    end

    [iMinX,iMaxX,iMinY,iMaxY] = segmentSweptBoxes(xi,yi,dimi);
    [jMinX,jMaxX,jMinY,jMaxY] = segmentSweptBoxes(xj,yj,dimj);

    overlapX = bsxfun(@ge,iMaxX,jMinX') & ...
               bsxfun(@ge,jMaxX',iMinX);

    overlapY = bsxfun(@ge,iMaxY,jMinY') & ...
               bsxfun(@ge,jMaxY',iMinY);

    tf = any(any(overlapX & overlapY));
end


%% ========================================================================
% SWEPT AABB FOR EACH PATH SEGMENT
% =========================================================================
function [minX,maxX,minY,maxY] = segmentSweptBoxes(x,y,dim)

    w = dim(1); h = dim(2);
    ovrw = dim(3); ovrh = dim(4);

    if numel(x) == 1
        x1 = x; x2 = x;
        y1 = y; y2 = y;
    else
        x1 = x(1:end-1); x2 = x(2:end);
        y1 = y(1:end-1); y2 = y(2:end);
    end

    minX = min(x1,x2) - ovrw;
    maxX = max(x1,x2) - ovrw + w;
    minY = min(y1,y2) - ovrh;
    maxY = max(y1,y2) - ovrh + h;
end
