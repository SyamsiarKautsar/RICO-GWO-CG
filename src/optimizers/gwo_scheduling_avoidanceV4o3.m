function [bestSol, bestFitness, history, info] = gwo_scheduling_avoidanceV4o3(hasil, varargin)
% V4o3 (RICO revision): identical to the previous version EXCEPT that the
% footprint+margin dimensions are computed ONCE per run (p.dimsAll) instead
% of calling pkgMarginDims inside every fitness evaluation. The values, and
% therefore every fitness value and the whole search trajectory, are
% bit-identical to the previous version; only the per-evaluation overhead is
% removed so that all optimizers share the same fitness implementation as
% gwo_conflictgraph_scheduling_avoidanceV4o3 (fair CPU comparison).
% GWO_SCHEDULING_AVOIDANCE  Grey Wolf Optimizer untuk menentukan waktu
% mulai (start delay) dan skala kecepatan tiap paket agar tidak ada
% tabrakan antar SEMUA pasangan paket, sambil meminimalkan makespan.
%
% Encoding, model pergerakan paket, dan fungsi fitness IDENTIK dengan
% ga_scheduling_avoidance.m & pso_scheduling_avoidance.m (sama-sama
% memakai cek_overlap_margin.m dgn parameter safetyFactor) -- supaya
% hasil GA, PSO, dan GWO bisa dibandingkan apple-to-apple.
%
% CARA KERJA GWO (Mirjalili et al., 2014):
%   Terinspirasi hierarki sosial & strategi berburu serigala abu-abu.
%   Tiap iterasi, 3 individu terbaik pada populasi dijadikan pemimpin:
%   alpha (terbaik), beta (kedua), delta (ketiga). Seluruh individu lain
%   (termasuk alpha/beta/delta sendiri) memperbarui posisi dengan
%   RATA-RATA tarikan menuju ketiga pemimpin tsb:
%       X1 = X_alpha - A1.*abs(C1.*X_alpha - X)
%       X2 = X_beta  - A2.*abs(C2.*X_beta  - X)
%       X3 = X_delta - A3.*abs(C3.*X_delta - X)
%       X_baru = (X1+X2+X3)/3
%   dengan A,C = koefisien acak yang dikontrol parameter "a" yang menurun
%   LINEAR dari 2 ke 0 sepanjang iterasi (mengontrol transisi dari
%   eksplorasi di awal ke eksploitasi di akhir). Tidak ada operator
%   crossover/mutasi (beda dari GA) maupun kecepatan/inertia (beda dari
%   PSO) -- pergerakan murni geometris menuju kombinasi 3 pemimpin, dan
%   parameter yang perlu di-tuning jauh lebih sedikit dari GA/PSO.
%
% INPUT
%   hasil    : struct keluaran maincekTabrakanN.m (butuh .n, .Nt, .L,
%              .sizes, .pathX, .pathY)
%   varargin : pasangan nama-nilai utk override parameter GWO, contoh:
%              gwo_scheduling_avoidance(hasil, 'maxIter', 200, 'swarmSize', 80)
%       swarmSize        jumlah serigala (default 60)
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
%       wCollision       bobot penalti per instance overlap (default 1000)
%       wMakespan        bobot makespan pada fitness (default 1)
%       safetyFactor     margin aman ekstra (lihat cek_overlap_margin.m),
%                        default 0.10
%       seed             seed RNG (opsional, utk reproducibility)
%       verbose          true/false untuk menampilkan/menonaktifkan semua fprintf (default true)
%
% OUTPUT
%   bestSol     : vector 1x(2n) posisi alpha terbaik [tstart vscale]
%   bestFitness : nilai fitness alpha terbaik (makin kecil makin baik)
%   history     : vector 1xmaxIter, fitness alpha tiap iterasi
%   info        : struct .tstart, .vscale, .Tnom, .finish, .makespan --
%                 format SAMA dgn keluaran ga_scheduling_avoidance.m /
%                 pso_scheduling_avoidance.m, jadi bisa langsung dipakai
%                 simulasiGA.m & animasiDTTS.m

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
    lb = [zeros(1,n),            p.vscaleMin*ones(1,n)];
    ub = [p.tstartMax*ones(1,n), p.vscaleMax*ones(1,n)];

    % ---- inisialisasi populasi serigala ----
    X = lb + rand(p.swarmSize, nGenes).*(ub-lb);
    fitX = zeros(p.swarmSize,1);
    collisionX = zeros(p.swarmSize,1);

    for k = 1:p.swarmSize
        [fitX(k), collisionX(k)] = ...
            hitungFitness(X(k,:), hasil, Tnom, sGrid, p);
    end

    [fitSorted, idxSorted] = sort(fitX);
    Xalpha = X(idxSorted(1),:); fitAlpha = fitSorted(1);
    Xbeta  = X(idxSorted(2),:); fitBeta  = fitSorted(2);
    Xdelta = X(idxSorted(3),:); fitDelta = fitSorted(3);

    collAlpha = collisionX(idxSorted(1));
    collBeta  = collisionX(idxSorted(2));
    collDelta = collisionX(idxSorted(3));

    % Iterasi pertama ketika optimizer menghasilkan minimal satu kandidat
    % tanpa pelanggaran safety-margin internal. Iterasi 0 = populasi awal.
    if any(collisionX == 0)
        firstFeasibleIter = 0;
    else
        firstFeasibleIter = NaN;
    end

    history = zeros(1,p.maxIter);
    if p.verbose
        fprintf('=== Menjalankan GWO Scheduling (%d serigala x %d iterasi) ===\n', ...
            p.swarmSize, p.maxIter);
    end

    for iter = 1:p.maxIter
        a = 2 - iter*(2/max(1,p.maxIter));   % menurun linear 2 -> 0

        for k = 1:p.swarmSize
            r1 = rand(1,nGenes); r2 = rand(1,nGenes);
            A1 = 2*a*r1 - a; C1 = 2*r2;
            D_alpha = abs(C1.*Xalpha - X(k,:));
            X1 = Xalpha - A1.*D_alpha;

            r1 = rand(1,nGenes); r2 = rand(1,nGenes);
            A2 = 2*a*r1 - a; C2 = 2*r2;
            D_beta = abs(C2.*Xbeta - X(k,:));
            X2 = Xbeta - A2.*D_beta;

            r1 = rand(1,nGenes); r2 = rand(1,nGenes);
            A3 = 2*a*r1 - a; C3 = 2*r2;
            D_delta = abs(C3.*Xdelta - X(k,:));
            X3 = Xdelta - A3.*D_delta;

            Xnew = (X1 + X2 + X3)/3;
            X(k,:) = min(max(Xnew, lb), ub);
        end

        for k = 1:p.swarmSize
            [fitX(k), collisionX(k)] = ...
                hitungFitness(X(k,:), hasil, Tnom, sGrid, p);
        end

        % Catat iterasi PERTAMA saat populasi menghasilkan kandidat feasible.
        if isnan(firstFeasibleIter) && any(collisionX == 0)
            firstFeasibleIter = iter;
        end

        % perbarui alpha, beta, delta dari populasi TERBARU (termasuk
        % kandidat baru yg mungkin lebih baik dari pemimpin lama)
        gabungX    = [Xalpha; Xbeta; Xdelta; X];
        gabungFit  = [fitAlpha; fitBeta; fitDelta; fitX];
        gabungColl = [collAlpha; collBeta; collDelta; collisionX];

        [fitSorted, idxSorted] = sort(gabungFit);

        id = idxSorted(1);
        Xalpha = gabungX(id,:); fitAlpha = fitSorted(1); collAlpha = gabungColl(id);

        id = idxSorted(2);
        Xbeta  = gabungX(id,:); fitBeta  = fitSorted(2); collBeta  = gabungColl(id);

        id = idxSorted(3);
        Xdelta = gabungX(id,:); fitDelta = fitSorted(3); collDelta = gabungColl(id);

        history(iter) = fitAlpha;
        if mod(iter,10) == 0 || iter == 1 || iter == p.maxIter
            % fprintf('  Iter %4d/%4d | best fitness (alpha) = %.3f\n', iter, p.maxIter, fitAlpha);
        end
    end

    bestSol     = Xalpha;
    bestFitness = fitAlpha;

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
    % Secara continuous-time, global shift tidak mengubah relative timing.
    % Karena evaluasi numerik diskrit, solusi tetap diaudit lagi sesudah shift.
    collisionCountBeforeShift = collAlpha;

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
        fprintf('\n=== Hasil GWO Scheduling ===\n');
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
    p.wCollision     = 1000;
    p.wMakespan      = 1;
    p.safetyFactor   = 0.10;
    p.verbose        = true;   % true: tampilkan fprintf, false: silent/benchmark
    p.seed           = [];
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