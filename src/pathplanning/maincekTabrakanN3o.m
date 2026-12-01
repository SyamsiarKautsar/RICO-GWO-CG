function hasil = maincekTabrakanN3o(n_paket, grid_size, inbounds, outbounds, sizes, Tf, Nt)
% MAINCEKTABRAKANN  Fungsi utama (menggantikan maincode_4/6/8_cek_tabrakan.m
% versi hardcode): generate reference path Q-Learning untuk n paket lalu
% menganalisa tabrakan mengikuti Algorithm I ("CountCollisions") pada
% paper "Fuzzy PD Tracking Control with Deterministic Trajectory Time
% Scheduling for Multi-Package Transfer in Four-Wheeled Omnidirectional
% Cellular Conveyors" (Kautsar et al.).
%
% INPUT
%   n_paket   : jumlah paket (skalar bulat, bebas: 2,4,6,8,10,dst)
%   grid_size : [x y] ukuran grid FOCC, mis. [13 14]
%   inbounds  : matrix n_paket x 2, titik inbound VIRTUAL (di luar grid),
%               format identik dengan inbound1,inbound2,... pada
%               maincode_4_cek_tabrakan.m. Setiap baris HARUS berada
%               tepat di batas grid: x=0, y=0, x=grid_size(1)+1, atau
%               y=grid_size(2)+1 (lihat func_QL.m untuk detail & error
%               yang jelas jika salah).
%   outbounds : matrix n_paket x 2, titik outbound VIRTUAL, aturan sama
%               seperti inbounds
%   sizes     : vector 1 x n_paket, ukuran paket (1 = S-type, 3 = M-type)
%               sesuai definisi pada cek_overlap.m
%   Tf        : (opsional) durasi acuan untuk interp_time, default 5
%   Nt        : (opsional) jumlah titik interpolasi waktu, default 100
%
% OUTPUT (struct hasil), field:
%   .n              jumlah paket
%   .sizes          disalin dari input
%   .Tf, .Nt        parameter interpolasi yang dipakai (PENTING: dipakai
%                   ulang oleh dtts_pps_scheduling.m, harus konsisten)
%   .paths          cell 1xn, path mentah Q-Learning [Kx2] (koordinat cell)
%   .pathX, .pathY  cell 1xn, path setelah interp_time (Nt titik, fraksi
%                   arc-length seragam s=0..1)
%   .L              vector 1xn, panjang arc-length path (satuan cell,
%                   dihitung dari path MENTAH -> presisi tinggi). Dipakai
%                   langsung oleh DTTS (Eq 17-30 pada paper).
%   .pathLength_cm  vector 1xn, estimasi jarak tempuh dalam cm (1 cell =
%                   20 cm), untuk pelaporan/perbandingan seperti Tabel 3/5
%                   pada paper
%   .Ncol           vector 1xn, JUMLAH PARTNER (paket lain) yang pernah
%                   bertabrakan dgn paket ke-i (hitungan BINER per
%                   pasangan: overlap sekali atau berkali-kali tetap
%                   dihitung 1 partner) -> sesuai Algorithm I & contoh
%                   pada paper "P1 has Ncol=3 (with P2,P3,P4)"
%   .NcolPair       matrix n x n, NcolPair(i,j) = jumlah instance overlap
%                   antara paket i & j sepanjang Nt titik waktu (dijumlah
%                   penuh, TIDAK berhenti di titik pertama). Dipakai utk
%                   diagnostik saja -- Ncol (ranking) memakai NcolPair>0
%   .crashIdx       matrix n x n, index waktu (1..Nt) saat overlap PERTAMA
%                   terdeteksi antara paket i & j (NaN jika tidak pernah
%                   overlap dalam Nt sampel). crashIdx(i,j)==crashIdx(j,i)
%   .crashPoint     cell n x n, crashPoint{i,j} = posisi (float, koordinat
%                   cell) paket i saat overlap pertama terhadap paket j

    if nargin < 6 || isempty(Tf); Tf = 5;   end
    if nargin < 7 || isempty(Nt); Nt = 100; end

    if size(inbounds,1) ~= n_paket || size(outbounds,1) ~= n_paket || numel(sizes) ~= n_paket
        error(['Jumlah baris "inbounds"/"outbounds" dan elemen "sizes" harus ', ...
               'sama dengan n_paket (', num2str(n_paket), ').']);
    end

    %% 1) Generate path dengan Q-Learning untuk tiap paket
    paths = cell(1,n_paket);
    fprintf('=== Path Planning (Q-Learning) untuk %d paket ===\n', n_paket);
    for i = 1:n_paket
        tS = tic;
        [a_i, ~, ~, ~] = func_QL(grid_size, inbounds(i,:), outbounds(i,:), [], i);
        paths{i} = a_i;
        fprintf('Paket %d: %d cell pada path, waktu QL = %.2f s\n', i, size(a_i,1), toc(tS));
    end

    %% 2) Interpolasi ke grid waktu seragam (fraksi arc-length s=0..1)
    pathX = cell(1,n_paket); pathY = cell(1,n_paket);
    for i = 1:n_paket
        [pathX{i}, pathY{i}] = interp_time(paths{i}, Tf, Nt);
    end

    %% 3) Panjang arc-length tiap path (dari path mentah -> presisi tinggi)
    L = zeros(1,n_paket);
    pathLength_cm = zeros(1,n_paket);
    for i = 1:n_paket
        segs = diff(paths{i});
        L(i) = sum(sqrt(sum(segs.^2,2)));      % satuan cell, dipakai oleh DTTS

        path_ori = (paths{i}*20) - 10;          % konversi ke cm, utk pelaporan
        d_cm = sqrt(sum(diff(path_ori).^2,2));
        pathLength_cm(i) = sum(d_cm);
    end

    %% 4) Deteksi tabrakan LENGKAP -> Algorithm I "CountCollisions"
    NcolPair   = zeros(n_paket,n_paket);
    crashIdx   = nan(n_paket,n_paket);
    crashPoint = cell(n_paket,n_paket);

    for i = 1:n_paket-1
        for j = i+1:n_paket
            nmin   = min(length(pathX{i}), length(pathX{j}));
            cnt    = 0;
            firstT = NaN;
            for t = 1:nmin
                status = cek_overlap(pathX{i}(t), pathY{i}(t), ...
                                      pathX{j}(t), pathY{j}(t), ...
                                      sizes(i), sizes(j));
                if status == 1
                    cnt = cnt + 1;
                    if isnan(firstT)
                        firstT = t;
                        crashPoint{i,j} = [pathX{i}(t) pathY{i}(t)];
                        crashPoint{j,i} = [pathX{j}(t) pathY{j}(t)];
                    end
                end
            end
            NcolPair(i,j) = cnt;
            NcolPair(j,i) = cnt;
            if ~isnan(firstT)
                crashIdx(i,j) = firstT;
                crashIdx(j,i) = firstT;
            end
        end
    end

    % PENTING: Ncol[i] pada Algorithm I adalah JUMLAH PAKET LAIN (partner)
    % yang pernah bertabrakan dengan paket ke-i (hitungan BINER per
    % pasangan: 1 jika pasangan tsb pernah overlap minimal sekali,
    % terlepas dari berapa kali/berapa lama overlap-nya) -- BUKAN jumlah
    % total instance overlap yang dijumlah dari seluruh titik waktu.
    % Ini dikonfirmasi dari contoh pada paper: "P1 has Ncol=3 (with
    % P2,P3,P4)" -- Ncol=3 karena ada 3 PARTNER, bukan 3 instance overlap.
    % NcolPair (instance count penuh) tetap disimpan terpisah di bawah
    % untuk keperluan diagnostik/pelaporan, tapi TIDAK dipakai utk ranking.
    Ncol = sum(NcolPair > 0, 2)';   % Ncol[i] = jumlah j dgn NcolPair(i,j)>0

    %% 5) Susun struct output
    hasil.n             = n_paket;
    hasil.sizes         = sizes;
    hasil.Tf            = Tf;
    hasil.Nt            = Nt;
    hasil.paths         = paths;
    hasil.pathX         = pathX;
    hasil.pathY         = pathY;
    hasil.L             = L;
    hasil.pathLength_cm = pathLength_cm;
    hasil.Ncol          = Ncol;
    hasil.NcolPair      = NcolPair;
    hasil.crashIdx      = crashIdx;
    hasil.crashPoint    = crashPoint;

    %% 6) Ringkasan cetak
    fprintf('\n=== Ringkasan Tabrakan & Panjang Path ===\n');
    for i = 1:n_paket
        lawan = find(NcolPair(i,:) > 0);
        if isempty(lawan)
            lawanStr = '-';
        else
            lawanStr = sprintf('P%d,', lawan); lawanStr(end) = [];
        end
        fprintf('P%-2d : Ncol=%-4d | Bertabrakan dgn=%-12s | Panjang Path=%.2f cm (%.3f cell)\n', ...
            i, Ncol(i), lawanStr, pathLength_cm(i), L(i));
    end
end
