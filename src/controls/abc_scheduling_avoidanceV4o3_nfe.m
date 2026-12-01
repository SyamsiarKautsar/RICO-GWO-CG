function [bestSol, bestFitness, history, info] = abc_scheduling_avoidanceV4o3_nfe(hasil, varargin)
% NFE copy of abc_scheduling_avoidanceV4o3: identical search, plus counters
% info.nEval (fitness evaluations, incl. final re-evaluation) and
% info.nScout (scout re-initialisations). Counters use no random numbers,
% so the search trajectory and schedule are bit-identical to the original.
% V4o3 (RICO revision): identical to the previous version EXCEPT that the
% footprint+margin dimensions are computed ONCE per run (p.dimsAll) instead
% of calling pkgMarginDims inside every fitness evaluation. The values, and
% therefore every fitness value and the whole search trajectory, are
% bit-identical to the previous version; only the per-evaluation overhead is
% removed so that all optimizers share the same fitness implementation as
% gwo_conflictgraph_scheduling_avoidanceV4o3 (fair CPU comparison).
% ABC_SCHEDULING_AVOIDANCE  Artificial Bee Colony (Karaboga, 2005) untuk
% menentukan waktu mulai (start delay) dan skala kecepatan tiap paket
% agar tidak ada tabrakan antar SEMUA pasangan paket, sambil
% meminimalkan makespan.
%
% Encoding, model pergerakan paket, dan fungsi fitness IDENTIK dengan
% ga_/pso_/gwo_scheduling_avoidance.m (sama-sama memakai
% cek_overlap_margin.m dgn parameter safetyFactor) -- supaya hasilnya
% bisa dibandingkan apple-to-apple.
%
% CARA KERJA ABC:
%   Meniru pembagian kerja koloni lebah madu. Populasi = "sumber
%   makanan" (food source = solusi), sejumlah swarmSize.
%   1) FASE EMPLOYED BEE: tiap sumber makanan i dieksplorasi via
%      perubahan SATU dimensi acak j:
%         v_i = x_i ; v_i(j) = x_i(j) + phi*(x_i(j) - x_k(j))
%      dgn k != i acak, phi ~ U(-1,1). Jika v_i lebih baik, gantikan x_i;
%      jika tidak, trial-counter(i) bertambah 1 (menandai "gagal
%      diperbaiki").
%   2) FASE ONLOOKER BEE: sejumlah swarmSize lebah lagi memilih sumber
%      makanan secara PROBABILISTIK (roulette wheel, peluang sebanding
%      fitness -- makin baik sumbernya, makin sering dipilih utk
%      dieksplorasi lebih lanjut), lalu eksplorasi sama seperti employed.
%   3) FASE SCOUT BEE: sumber makanan yang trial-counternya melebihi
%      "limit" (gagal diperbaiki terlalu lama -> dianggap MANDEK/stuck di
%      local optimum) DIBUANG dan diganti sumber baru acak. Mekanisme
%      inilah yang membuat ABC punya daya anti-STAGNASI/premature
%      convergence yang relatif kuat dibanding GA/PSO/GWO.
%
% INPUT
%   hasil    : struct keluaran maincekTabrakanN.m
%   varargin : pasangan nama-nilai, mis. abc_scheduling_avoidance(hasil,'limit',30)
%       swarmSize        jumlah sumber makanan (default 60)
%       maxIter          jumlah iterasi/cycle (default 150)
%       limit            batas trial sebelum sumber makanan di-scout
%                        (default [] -> otomatis = round(swarmSize*2n/2),
%                        aturan umum Karaboga: SN*D/2)
%       tstartMax, vscaleMin/Max, vNom, cellSize, dt, tCap, wCollision,
%       wMakespan, safetyFactor, seed : sama seperti ga/pso/gwo
%       verbose          true/false untuk menampilkan/menonaktifkan semua fprintf (default true)
%
% OUTPUT
%   bestSol, bestFitness, history, info : format IDENTIK dgn
%   ga_/pso_/gwo_scheduling_avoidance.m

    p = defaultParams();
    if ~isempty(varargin)
        for k = 1:2:numel(varargin)
            p.(varargin{k}) = varargin{k+1};
        end
    end
    if ~isempty(p.seed); rng(p.seed); end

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
    lb = [zeros(1,n),            p.vscaleMin*ones(1,n)];
    ub = [p.tstartMax*ones(1,n), p.vscaleMax*ones(1,n)];

    if isempty(p.limit)
        p.limit = round(p.swarmSize * nGenes / 2);   % aturan umum Karaboga: SN*D/2
    end

    % ---- inisialisasi sumber makanan ----
    X = lb + rand(p.swarmSize, nGenes).*(ub-lb);
    fitX = zeros(p.swarmSize,1);
    collisionX = zeros(p.swarmSize,1);
    for k = 1:p.swarmSize
        [fitX(k), collisionX(k)] = hitungFitness(X(k,:), hasil, Tnom, sGrid, p);
    end
    trial = zeros(p.swarmSize,1);
    nEval = p.swarmSize; nScout = 0;

    [bestFitness, idxBest] = min(fitX);
    bestSol = X(idxBest,:);
    bestCollisionCount = collisionX(idxBest);

    if any(collisionX == 0)
        firstFeasibleIter = 0;
    else
        firstFeasibleIter = NaN;
    end

    history = zeros(1,p.maxIter);
    if p.verbose
        fprintf('=== Menjalankan ABC Scheduling (%d sumber makanan x %d cycle, limit=%d) ===\n', ...
            p.swarmSize, p.maxIter, p.limit);
    end

    for iter = 1:p.maxIter
        % ---- 1) FASE EMPLOYED BEE ----
        for i = 1:p.swarmSize
            j = randi(nGenes);
            k = randi(p.swarmSize);
            while k == i; k = randi(p.swarmSize); end
            phi = -1 + 2*rand();

            v = X(i,:);
            v(j) = X(i,j) + phi*(X(i,j) - X(k,j));
            v = min(max(v, lb), ub);
            [fv, cv] = hitungFitness(v, hasil, Tnom, sGrid, p); nEval = nEval + 1;

            if fv < fitX(i)
                X(i,:) = v; fitX(i) = fv; collisionX(i) = cv; trial(i) = 0;
            else
                trial(i) = trial(i) + 1;
            end
        end

        % ---- probabilitas seleksi utk fase onlooker (roulette wheel) ----
        kualitas = 1 ./ (1 + fitX);           % makin kecil fitness -> makin besar kualitas
        probs = kualitas / sum(kualitas);
        kumulatif = cumsum(probs);

        % ---- 2) FASE ONLOOKER BEE ----
        for i = 1:p.swarmSize
            selIdx = find(rand() <= kumulatif, 1, 'first');
            if isempty(selIdx); selIdx = p.swarmSize; end

            j = randi(nGenes);
            k = randi(p.swarmSize);
            while k == selIdx; k = randi(p.swarmSize); end
            phi = -1 + 2*rand();

            v = X(selIdx,:);
            v(j) = X(selIdx,j) + phi*(X(selIdx,j) - X(k,j));
            v = min(max(v, lb), ub);
            [fv, cv] = hitungFitness(v, hasil, Tnom, sGrid, p); nEval = nEval + 1;

            if fv < fitX(selIdx)
                X(selIdx,:) = v; fitX(selIdx) = fv; collisionX(selIdx) = cv; trial(selIdx) = 0;
            else
                trial(selIdx) = trial(selIdx) + 1;
            end
        end

        % ---- 3) FASE SCOUT BEE ----
        stuckIdx = find(trial > p.limit);
        for ii = 1:numel(stuckIdx)
            i = stuckIdx(ii);
            X(i,:) = lb + rand(1,nGenes).*(ub-lb);
            [fitX(i), collisionX(i)] = hitungFitness(X(i,:), hasil, Tnom, sGrid, p);
            trial(i) = 0; nEval = nEval + 1; nScout = nScout + 1;
        end

        [curBest, idxCur] = min(fitX);
        if curBest < bestFitness
            bestFitness = curBest;
            bestSol = X(idxCur,:);
            bestCollisionCount = collisionX(idxCur);
        end

        if isnan(firstFeasibleIter) && any(collisionX == 0)
            firstFeasibleIter = iter;
        end

        history(iter) = bestFitness;
        if mod(iter,10) == 0 || iter == 1 || iter == p.maxIter
            % fprintf('  Cycle %4d/%4d | scout=%d sumber | best fitness = %.3f\n', ...
            %     iter, p.maxIter, numel(stuckIdx), bestFitness);
        end
    end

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
    info.delayShift = min(info.tstart);
    collisionCountBeforeShift = bestCollisionCount;
    if info.delayShift > 0
        info.tstart   = info.tstart - info.delayShift;
        info.finish   = info.tstart + Tnom./info.vscale;
        info.makespan = max(info.finish);
        bestSol(1:n)  = info.tstart;

        % Evaluasi ulang fitness dari bestSol yang sudah digeser, supaya
        % bestFitness tetap konsisten dgn hitungFitness (bukan cuma
        % asumsi aritmetik wMakespan*delayShift) -- collisionCount
        % seharusnya tidak berubah, hanya makespan yang turun.
        [bestFitness, bestCollisionCount] = hitungFitness(bestSol, hasil, Tnom, sGrid, p);
        nEval = nEval + 1;

        if p.verbose
            fprintf(['Pergeseran global delay start diterapkan: -%.3f s ', ...
                '(tstart minimum sebelumnya belum 0; makespan & fitness ', ...
                'diperbarui, collisionCount tidak berubah)\n'], info.delayShift);
        end
    end

    info.nEval = nEval; info.nScout = nScout; info.limit = p.limit;
    info.firstFeasibleIter = firstFeasibleIter;
    info.collisionCountBeforeShift = collisionCountBeforeShift;
    info.collisionCount = bestCollisionCount;
    info.delayShiftChangedCollision = (collisionCountBeforeShift ~= bestCollisionCount);
    info.dtFitness = p.dt;
    info.tCap = p.tCap;
    info.safetyFactor = p.safetyFactor;

    if p.verbose
        fprintf('\n=== Hasil ABC Scheduling ===\n');
        fprintf('%-6s %-10s %-10s %-10s\n', 'Paket','tstart(s)','vscale','finish(s)');
        for i = 1:n
            fprintf('P%-5d %-10.3f %-10.3f %-10.3f\n', i, info.tstart(i), info.vscale(i), info.finish(i));
        end
        fprintf('Makespan (waktu selesai paket terakhir) = %.3f s\n', info.makespan);
        fprintf('Fitness terbaik = %.3f  (0 = tanpa penalti tabrakan sama sekali)\n', bestFitness);
    end
end

function p = defaultParams()
    p.swarmSize      = 60;
    p.maxIter        = 150;
    p.limit          = [];    % auto: round(swarmSize*nGenes/2)
    p.tstartMax      = 8;
    p.vscaleMin      = 0.3;
    p.vscaleMax      = 1.4;
    p.vNom           = 40;     % kecepatan nominal @ vscale=1 [cm/s]
    p.cellSize       = 20;     % ukuran sel FOCC [cm]
    p.dt             = 0.01;  % validated temporal resolution
    p.tCap           = Inf;   % evaluate full candidate makespan
    p.wCollision     = 1000;
    p.wMakespan      = 1;
    p.safetyFactor   = 0.10;
    p.verbose        = true;   % true: tampilkan fprintf, false: silent/benchmark
    p.seed           = [];
end

function [fit, collisionCount] = hitungFitness(chrom, hasil, Tnom, sGrid, p)
% Versi tervektorkan, identik dgn ga_/pso_/gwo_scheduling_avoidance.m
    n = hasil.n;
    tstart = chrom(1:n);
    vscale = chrom(n+1:2*n);
    finish = tstart + Tnom./vscale;
    makespan = max(finish);

    tVec = 0:p.dt:min(p.tCap, makespan);
    nT = numel(tVec);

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

    collisionCount = 0;
    for i = 1:n-1
        wi = p.dimsAll(i,1); hi = p.dimsAll(i,2); ovrwi = p.dimsAll(i,3); ovrhi = p.dimsAll(i,4);
        for j = i+1:n
            wj = p.dimsAll(j,1); hj = p.dimsAll(j,2); ovrwj = p.dimsAll(j,3); ovrhj = p.dimsAll(j,4);

            validMask = ~isnan(X(i,:)) & ~isnan(X(j,:));
            xs = max(X(i,:)-ovrwi, X(j,:)-ovrwj);
            xe = min(X(i,:)-ovrwi+wi, X(j,:)-ovrwj+wj);
            ys = max(Y(i,:)-ovrhi, Y(j,:)-ovrhj);
            ye = min(Y(i,:)-ovrhi+hi, Y(j,:)-ovrhj+hj);

            collideMask = validMask & (xe-xs >= 0) & (ye-ys >= 0);
            collisionCount = collisionCount + sum(collideMask);
        end
    end

    fit = p.wCollision*collisionCount + p.wMakespan*makespan;
end

function [w,h,ovrw,ovrh] = pkgMarginDims(sizeCode, safetyFactor)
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