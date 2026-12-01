function [bestSol, bestFitness, history, info] = cuckoo_scheduling_avoidanceV4o3(hasil, varargin)
% V4o3 (RICO revision): identical to the previous version EXCEPT that the
% footprint+margin dimensions are computed ONCE per run (p.dimsAll) instead
% of calling pkgMarginDims inside every fitness evaluation. The values, and
% therefore every fitness value and the whole search trajectory, are
% bit-identical to the previous version; only the per-evaluation overhead is
% removed so that all optimizers share the same fitness implementation as
% gwo_conflictgraph_scheduling_avoidanceV4o3 (fair CPU comparison).
% CUCKOO_SCHEDULING_AVOIDANCE  Cuckoo Search (Yang & Deb, 2009) untuk
% menentukan waktu mulai (start delay) dan skala kecepatan tiap paket
% agar tidak ada tabrakan antar SEMUA pasangan paket, sambil
% meminimalkan makespan.
%
% Encoding, model pergerakan paket, dan fungsi fitness IDENTIK dengan
% ga_/pso_/gwo_/abc_scheduling_avoidance.m -- supaya hasilnya bisa
% dibandingkan apple-to-apple.
%
% CARA KERJA CUCKOO SEARCH:
%   Meniru perilaku parasitisme induk burung Cuckoo (menaruh telur di
%   sarang burung lain) dikombinasikan dgn LEVY FLIGHT (random walk
%   berekor gemuk -- sesekali melompat SANGAT JAUH, bukan cuma langkah
%   kecil bertahap spt PSO/GWO). Ini membuat Cuckoo Search punya
%   kemampuan "melompat keluar" dari local optimum yang relatif kuat.
%
%   1) GENERATE CUCKOO BARU via Levy flight, dari posisi sarang ke-i:
%        step ~ Levy(beta)   (distribusi Mantegna, ekor gemuk)
%        x_baru = x_i + alpha0*(ub-lb).*step
%      Telur baru ini "dititipkan" ke sarang acak j; jika lebih baik
%      dari telur asli di sarang j, sarang j diperbarui (telur asli
%      "ketahuan" & diganti).
%   2) DISCOVERY & ABANDONMENT: dengan peluang pa, host burung menyadari
%      telur cuckoo di sarangnya & membuang/membangun sarang baru
%      (random walk berbasis selisih 2 sarang acak lain).
%
% INPUT
%   hasil    : struct keluaran maincekTabrakanN.m
%   varargin : pasangan nama-nilai, mis. cuckoo_scheduling_avoidance(hasil,'pa',0.3)
%       swarmSize   jumlah sarang (default 60)
%       maxIter     jumlah iterasi (default 150)
%       pa          peluang sarang "ditemukan" & dibuang/diganti tiap
%                   iterasi (default 0.25, standar literatur)
%       alpha0      skala langkah Levy flight, sbg fraksi dari lebar
%                   rentang pencarian tiap dimensi (default 0.1 = 10%
%                   dari rentang [lb,ub] per dimensi)
%       beta        eksponen distribusi Levy (default 1.5, standar)
%       tstartMax, vscaleMin/Max, vNom, cellSize, dt, tCap, wCollision,
%       wMakespan, safetyFactor, seed : sama seperti ga/pso/gwo/abc
%       verbose          true/false untuk menampilkan/menonaktifkan semua fprintf (default true)
%
% OUTPUT
%   bestSol, bestFitness, history, info : format IDENTIK dgn
%   ga_/pso_/gwo_/abc_scheduling_avoidance.m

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
    rangeLU = ub - lb;

    % ---- inisialisasi sarang ----
    X = lb + rand(p.swarmSize, nGenes).*rangeLU;
    fitX = zeros(p.swarmSize,1);
    collisionX = zeros(p.swarmSize,1);
    for k = 1:p.swarmSize
        [fitX(k), collisionX(k)] = hitungFitness(X(k,:), hasil, Tnom, sGrid, p);
    end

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
        fprintf('=== Menjalankan Cuckoo Search Scheduling (%d sarang x %d iterasi, pa=%.2f) ===\n', ...
            p.swarmSize, p.maxIter, p.pa);
    end

    for iter = 1:p.maxIter
        % ---- 1) generate cuckoo baru via Levy flight ----
        for i = 1:p.swarmSize
            step = levyFlight(nGenes, p.beta);
            newSol = X(i,:) + p.alpha0 * rangeLU .* step;
            newSol = min(max(newSol, lb), ub);
            [fNew, cNew] = hitungFitness(newSol, hasil, Tnom, sGrid, p);

            j = randi(p.swarmSize);   % sarang acak yg "dititipi"
            if fNew < fitX(j)
                X(j,:) = newSol;
                fitX(j) = fNew;
                collisionX(j) = cNew;
            end
        end

        % ---- 2) discovery & abandonment (peluang pa per-dimensi) ----
        K = rand(p.swarmSize, nGenes) > p.pa;   % true = pertahankan dimensi ini
        idx1 = randperm(p.swarmSize);
        idx2 = randperm(p.swarmSize);
        stepAcak = rand(p.swarmSize, nGenes) .* (X(idx1,:) - X(idx2,:));
        newNests = X + stepAcak .* (~K);
        newNests = min(max(newNests, lb), ub);

        for i = 1:p.swarmSize
            [fNew, cNew] = hitungFitness(newNests(i,:), hasil, Tnom, sGrid, p);
            if fNew < fitX(i)
                X(i,:) = newNests(i,:);
                fitX(i) = fNew;
                collisionX(i) = cNew;
            end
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
            % fprintf('  Iter %4d/%4d | best fitness = %.3f\n', iter, p.maxIter, bestFitness);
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

        if p.verbose
            fprintf(['Pergeseran global delay start diterapkan: -%.3f s ', ...
                '(tstart minimum sebelumnya belum 0; makespan & fitness ', ...
                'diperbarui, collisionCount tidak berubah)\n'], info.delayShift);
        end
    end

    info.firstFeasibleIter = firstFeasibleIter;
    info.collisionCountBeforeShift = collisionCountBeforeShift;
    info.collisionCount = bestCollisionCount;
    info.delayShiftChangedCollision = (collisionCountBeforeShift ~= bestCollisionCount);
    info.dtFitness = p.dt;
    info.tCap = p.tCap;
    info.safetyFactor = p.safetyFactor;

    if p.verbose
        fprintf('\n=== Hasil Cuckoo Search Scheduling ===\n');
        fprintf('%-6s %-10s %-10s %-10s\n', 'Paket','tstart(s)','vscale','finish(s)');
        for i = 1:n
            fprintf('P%-5d %-10.3f %-10.3f %-10.3f\n', i, info.tstart(i), info.vscale(i), info.finish(i));
        end
        fprintf('Makespan (waktu selesai paket terakhir) = %.3f s\n', info.makespan);
        fprintf('Fitness terbaik = %.3f  (0 = tanpa penalti tabrakan sama sekali)\n', bestFitness);
    end
end

function step = levyFlight(dim, beta)
% Levy flight via algoritma Mantegna -- distribusi step ekor-gemuk,
% sesekali menghasilkan lompatan jauh lebih besar dari langkah normal.
    sigma_u = (gamma(1+beta)*sin(pi*beta/2) / ...
               (gamma((1+beta)/2)*beta*2^((beta-1)/2)))^(1/beta);
    u = randn(1,dim) * sigma_u;
    v = randn(1,dim);
    step = u ./ (abs(v).^(1/beta));
end

function p = defaultParams()
    p.swarmSize      = 60;
    p.maxIter        = 150;
    p.pa             = 0.25;
    p.alpha0         = 0.1;
    p.beta           = 1.5;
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
% Versi tervektorkan, identik dgn ga_/pso_/gwo_/abc_scheduling_avoidance.m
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