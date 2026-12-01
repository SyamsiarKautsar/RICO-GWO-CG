function [bestSol, bestFitness, history, info] = ga_scheduling_avoidanceV4o3(hasil, varargin)
% V4o3 (RICO revision): identical to the previous version EXCEPT that the
% footprint+margin dimensions are computed ONCE per run (p.dimsAll) instead
% of calling pkgMarginDims inside every fitness evaluation. The values, and
% therefore every fitness value and the whole search trajectory, are
% bit-identical to the previous version; only the per-evaluation overhead is
% removed so that all optimizers share the same fitness implementation as
% gwo_conflictgraph_scheduling_avoidanceV4o3 (fair CPU comparison).
% GA_SCHEDULING_AVOIDANCE  Genetic Algorithm untuk menentukan waktu mulai
% (start delay) dan skala kecepatan tiap paket agar TIDAK ada tabrakan
% antar SEMUA pasangan paket (bukan hanya rank berurutan seperti DTTS),
% sambil meminimalkan makespan (waktu selesai paket terakhir).
%
% Berbeda dari DTTS (dtts_pps_scheduling.m) yang closed-form dan hanya
% menjadwalkan pasangan rank-k vs rank-(k-1), GA di sini mengevaluasi
% SEMUA pasangan (i,j) sekaligus melalui fungsi fitness, sehingga bisa
% menutup celah "non-adjacent-rank collision" yang tidak tertangani DTTS.
% Trade-off: GA bersifat heuristik/iteratif (tidak closed-form), lebih
% lambat, dan tidak menjamin solusi optimal global atau 100% bebas
% tabrakan (tergantung jumlah generasi & parameter).
%
% MODEL PERGERAKAN per paket i:
%   - Sebelum t = tstart_i        : paket belum ada di grid (NaN)
%   - tstart_i <= t <= finish_i   : posisi = interpolasi arc-length path
%                                   pada fraksi s = (t-tstart_i)*vscale_i/Tnom_i
%   - Setelah t = finish_i        : paket sudah keluar grid (NaN)
%   dengan Tnom_i = L_i / v_ref (durasi tempuh nominal pd vscale_i=1),
%   v_ref = vNom/cellSize = 40/20 = 2 cell/s (V4b; sebelumnya
%   L_max/TfNomMax, yang memaksa path terpanjang selalu 8.55 s).
%
% INPUT
%   hasil    : struct keluaran maincekTabrakanN.m (butuh .n, .Nt, .L,
%              .sizes, .pathX, .pathY)
%   varargin : pasangan nama-nilai utk override parameter GA, contoh:
%              ga_scheduling_avoidance(hasil, 'maxGen', 200, 'popSize', 80)
%       popSize          jumlah individu per generasi (default 60)
%       maxGen           jumlah generasi (default 150)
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
%                        detik (default 0.1) - makin kecil makin akurat
%                        tapi makin lambat
%       tCap             batas atas waktu simulasi evaluasi, detik
%                        (default 20)
%       eliteCount       jumlah individu terbaik yg dipertahankan tiap
%                        generasi (default 4)
%       tournamentSize   ukuran tournament selection (default 3)
%       crossoverRate    peluang crossover (default 0.85)
%       mutationRate     peluang mutasi per gen (default 0.25)
%       mutationSigmaT   std dev mutasi utk tstart, detik (default 0.6)
%       mutationSigmaV   std dev mutasi utk vscale (default 0.15)
%       wCollision       bobot penalti per instance overlap (default 1000)
%       wMakespan        bobot makespan pada fitness (default 1)
%       seed             seed RNG (opsional, utk reproducibility)
%       verbose          true/false untuk menampilkan/menonaktifkan semua fprintf (default true)
%
% OUTPUT
%   bestSol     : vector 1x(2n) kromosom terbaik [tstart(1..n) vscale(1..n)]
%   bestFitness : nilai fitness terbaik (makin kecil makin baik)
%   history     : vector 1xmaxGen, fitness terbaik tiap generasi
%   info        : struct berisi .tstart, .vscale, .Tnom, .finish (vector
%                 1xn) dan .makespan (skalar) - siap dipakai simulasiGA.m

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

    nGenes = 2*n;                 % [tstart(1..n), vscale(1..n)]

    % V4o3: footprint + safety-margin dimensions computed once per run.
    p.dimsAll = zeros(n,4);
    for ii = 1:n
        [p.dimsAll(ii,1), p.dimsAll(ii,2), p.dimsAll(ii,3), p.dimsAll(ii,4)] = ...
            pkgMarginDims(hasil.sizes(ii), p.safetyFactor);
    end
    lb = [zeros(1,n),          p.vscaleMin*ones(1,n)];
    ub = [p.tstartMax*ones(1,n), p.vscaleMax*ones(1,n)];

    % ---- inisialisasi populasi ----
    pop = lb + rand(p.popSize, nGenes).*(ub-lb);
    fitness = zeros(p.popSize,1);
    collisionPop = zeros(p.popSize,1);
    for k = 1:p.popSize
        [fitness(k), collisionPop(k)] = hitungFitness(pop(k,:), hasil, Tnom, sGrid, p);
    end

    if any(collisionPop == 0)
        firstFeasibleIter = 0;
    else
        firstFeasibleIter = NaN;
    end

    history = zeros(1,p.maxGen);
    if p.verbose
        fprintf('=== Menjalankan GA Scheduling (%d individu x %d generasi) ===\n', ...
            p.popSize, p.maxGen);
    end

    for gen = 1:p.maxGen
        [fitness, idxSort] = sort(fitness);
        pop = pop(idxSort,:);
        collisionPop = collisionPop(idxSort,:);
        history(gen) = fitness(1);

        newPop = pop(1:p.eliteCount,:);        % elitism
        while size(newPop,1) < p.popSize
            parent1 = tournamentSelect(pop, fitness, p.tournamentSize);
            parent2 = tournamentSelect(pop, fitness, p.tournamentSize);
            if rand < p.crossoverRate
                alpha = rand(1,nGenes);
                child = alpha.*parent1 + (1-alpha).*parent2;   % blend crossover
            else
                child = parent1;
            end
            mutMask = rand(1,nGenes) < p.mutationRate;
            sigma   = [p.mutationSigmaT*ones(1,n), p.mutationSigmaV*ones(1,n)];
            child(mutMask) = child(mutMask) + randn(1,sum(mutMask)).*sigma(mutMask);
            child = min(max(child, lb), ub);
            newPop(end+1,:) = child; %#ok<AGROW>
        end
        pop = newPop(1:p.popSize,:);

        for k = 1:p.popSize
            [fitness(k), collisionPop(k)] = hitungFitness(pop(k,:), hasil, Tnom, sGrid, p);
        end

        if isnan(firstFeasibleIter) && any(collisionPop == 0)
            firstFeasibleIter = gen;
        end

        if mod(gen,10) == 0 || gen == 1 || gen == p.maxGen
            % fprintf('  Gen %4d/%4d | best fitness = %.3f\n', gen, p.maxGen, min(fitness));
        end
    end

    [bestFitness, idxBest] = min(fitness);
    bestSol = pop(idxBest,:);
    bestCollisionCount = collisionPop(idxBest);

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
        fprintf('\n=== Hasil GA Scheduling ===\n');
        fprintf('%-6s %-10s %-10s %-10s\n', 'Paket','tstart(s)','vscale','finish(s)');
        for i = 1:n
            fprintf('P%-5d %-10.3f %-10.3f %-10.3f\n', i, info.tstart(i), info.vscale(i), info.finish(i));
        end
        fprintf('Makespan (waktu selesai paket terakhir) = %.3f s\n', info.makespan);
        fprintf('Fitness terbaik = %.3f  (0 = tanpa penalti tabrakan sama sekali)\n', bestFitness);
    end
end

function p = defaultParams()
    p.popSize        = 60;
    p.maxGen         = 150;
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
    p.dt             = 0.01;  % validated temporal resolution
    p.tCap           = Inf;   % evaluate full candidate makespan
    p.eliteCount     = 4;
    p.tournamentSize = 3;
    p.crossoverRate  = 0.85;
    p.mutationRate   = 0.25;
    p.mutationSigmaT = 0.6;
    p.mutationSigmaV = 0.15;
    p.wCollision     = 1000;
    p.wMakespan      = 1;
    p.safetyFactor   = 0.10;  % margin aman ekstra = safetyFactor * diagonal
                               % paket, DITAMBAHKAN KE KEDUA SUMBU (x&y),
                               % jadi efeknya lebih besar dari sekadar
                               % "safetyFactor * diagonal" sekali jalan.
                               % Contoh utk paket M (diag~2.37 cell):
                               %   0.15 -> ovrw/ovrh nambah ~0.36 cell (~34%)
                               %   0.5  -> ovrw/ovrh nambah ~1.19 cell (>100%, TERLALU BESAR)
                               % Mulai dari nilai kecil (0.1-0.2) dulu.
                               % 0 = tanpa margin ekstra (spt cek_overlap asli)
    p.verbose        = true;   % true: tampilkan fprintf, false: silent/benchmark
    p.seed           = [];
end

function [fit, collisionCount] = hitungFitness(chrom, hasil, Tnom, sGrid, p)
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

    % ---- overlap semua pasangan: operasi array, TANPA loop per-waktu ----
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

function best = tournamentSelect(pop, fitness, k)
    idx = randi(size(pop,1), 1, k);
    [~, bestIdx] = min(fitness(idx));
    best = pop(idx(bestIdx), :);
end