function [laporan, laporanMargin] = verifikasiTabrakanMarginV2o(hasil, X_t, Y_t, t_vec, safetyFactor, verbose)
% VERIFIKASITABRAKANMARGIN  Pengembangan dari verifikasiTabrakanDTTS.m.
% Mengecek SEMUA pasangan paket (i,j), i<j, dengan DUA kriteria:
%
%   1) OVERLAP FISIK  : footprint asli paket (cek_overlap.m, TANPA margin)
%                       -> identik dgn verifikasiTabrakanDTTS.m lama
%   2) PELANGGARAN MARGIN AMAN : footprint diperbesar safetyFactor*diagonal
%                       ke semua sisi -> KRITERIA YANG SAMA dgn penalti
%                       collisionCount di fungsi fitness optimizer
%                       (pkgMarginDims di *_scheduling_avoidanceV4b.m)
%
% Dengan begini fitness optimizer (mis. 2008.090 = 2 pelanggaran margin
% + makespan) bisa dijelaskan: pelanggaran margin != tabrakan fisik.
%
% INPUT
%   hasil        : struct keluaran maincekTabrakanN3.m (.sizes, .n)
%   X_t,Y_t,t_vec: keluaran simulasiGA.m / simulasiDTTS.m
%   safetyFactor : (opsional) margin aman, SAMA dgn yg dipakai optimizer.
%                  Jika dikosongkan / tidak diberikan, hanya cek fisik.
%   verbose      : (opsional) true = cetak laporan (default), false = diam
%                  (berguna utk studi banyak run, mis. OFAT)
%
% OUTPUT
%   laporan       : struct array pasangan yg OVERLAP FISIK
%                   (.i, .j, .waktuOverlap, .jumlahFrame) -- format sama
%                   dgn verifikasiTabrakanDTTS.m
%   laporanMargin : struct array pasangan yg MELANGGAR MARGIN AMAN (format
%                   sama). Kosong jika safetyFactor tidak diberikan.
%
% CATATAN: jumlah frame pelanggaran margin di sini bisa berbeda dari
% collisionCount di fitness bila grid waktunya berbeda. Pada studi final
% disarankan dt fitness = dt verifikasi = 0.01 s untuk konsistensi temporal.

    if nargin < 5; safetyFactor = []; end
    if nargin < 6 || isempty(verbose); verbose = true; end
    cekMargin = ~isempty(safetyFactor);

    n = hasil.n;
    laporan       = struct('i',{},'j',{},'waktuOverlap',{},'jumlahFrame',{});
    laporanMargin = struct('i',{},'j',{},'waktuOverlap',{},'jumlahFrame',{});
    cnt = 0; cntM = 0;

    for i = 1:n-1
        if cekMargin
            [wi,hi,ovrwi,ovrhi] = pkgMarginDims(hasil.sizes(i), safetyFactor);
        end
        for j = i+1:n
            if cekMargin
                [wj,hj,ovrwj,ovrhj] = pkgMarginDims(hasil.sizes(j), safetyFactor);
            end
            idxOverlap = [];
            idxMargin  = [];
            for it = 1:numel(t_vec)
                if isnan(X_t(i,it)) || isnan(X_t(j,it)); continue; end

                % (1) overlap fisik
                st = cek_overlap(X_t(i,it), Y_t(i,it), X_t(j,it), Y_t(j,it), ...
                                 hasil.sizes(i), hasil.sizes(j));
                if st == 1
                    idxOverlap(end+1) = it; %#ok<AGROW>
                end

                % (2) pelanggaran margin aman (logika identik fitness)
                if cekMargin
                    xs = max(X_t(i,it)-ovrwi, X_t(j,it)-ovrwj);
                    xe = min(X_t(i,it)-ovrwi+wi, X_t(j,it)-ovrwj+wj);
                    ys = max(Y_t(i,it)-ovrhi, Y_t(j,it)-ovrhj);
                    ye = min(Y_t(i,it)-ovrhi+hi, Y_t(j,it)-ovrhj+hj);
                    if (xe-xs >= 0) && (ye-ys >= 0)
                        idxMargin(end+1) = it; %#ok<AGROW>
                    end
                end
            end

            if ~isempty(idxOverlap)
                cnt = cnt + 1;
                laporan(cnt).i = i; laporan(cnt).j = j;
                laporan(cnt).waktuOverlap = t_vec(idxOverlap);
                laporan(cnt).jumlahFrame  = numel(idxOverlap);
            end
            if ~isempty(idxMargin)
                cntM = cntM + 1;
                laporanMargin(cntM).i = i; laporanMargin(cntM).j = j;
                laporanMargin(cntM).waktuOverlap = t_vec(idxMargin);
                laporanMargin(cntM).jumlahFrame  = numel(idxMargin);
            end
        end
    end

    %% ---- Cetak laporan ----
    if ~verbose; return; end

    fprintf('\n=== Verifikasi SEMUA Pasangan ===\n');
    fprintf('[1] Overlap FISIK (footprint asli, tanpa margin):\n');
    if isempty(laporan)
        fprintf('    Tidak ada overlap fisik sama sekali. Bagus!\n');
    else
        for k = 1:numel(laporan)
            fprintf('    P%d - P%d : OVERLAP di %d frame, t = %.2f s s/d %.2f s\n', ...
                laporan(k).i, laporan(k).j, laporan(k).jumlahFrame, ...
                laporan(k).waktuOverlap(1), laporan(k).waktuOverlap(end));
        end
    end

    if cekMargin
        fprintf('[2] Pelanggaran MARGIN AMAN (safetyFactor = %.2f, kriteria fitness):\n', safetyFactor);
        if isempty(laporanMargin)
            fprintf('    Tidak ada pelanggaran margin aman.\n');
        else
            for k = 1:numel(laporanMargin)
                fprintf('    P%d - P%d : masuk margin di %d frame, t = %.2f s s/d %.2f s\n', ...
                    laporanMargin(k).i, laporanMargin(k).j, laporanMargin(k).jumlahFrame, ...
                    laporanMargin(k).waktuOverlap(1), laporanMargin(k).waktuOverlap(end));
            end
            if isempty(laporan)
                fprintf(['    -> Paket saling mendekat di bawah jarak aman, TETAPI\n', ...
                         '       footprint fisik tidak pernah bersentuhan.\n']);
            end
        end
    end
end

function [w,h,ovrw,ovrh] = pkgMarginDims(sizeCode, safetyFactor)
% Replikasi PERSIS pkgMarginDims di *_scheduling_avoidanceV4b.m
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