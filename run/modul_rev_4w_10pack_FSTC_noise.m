% FOCC 4-roda — Pengiriman 10 Paket Simultan (Scenario IV) — UJI NOISE FSTC
%
% Dikembangkan dari modul_rev_4w_10pack_FSTC_optimasi.m untuk menjawab
% Reviewer 1 poin 6 ("tracking disturbances ... on safety and tracking performance").
%
% Model gangguan (mengikuti Zaman & Wu, IEEE Access 2023, Fig. 3):
%   Gaussian noise (mean 0) disuntikkan ke UMPAN BALIK POSISI paket:
%       x_meas = x_true + n,   n ~ N(0, sigma^2)   per sumbu, per paket (independen)
%   - Nilai noise berganti tiap NZ.Ts (periode sensor, mis. kamera 100 Hz) dan
%     ditahan di antaranya (sample-and-hold); posisi sejati tetap diperbarui tiap dt.
%   - sigma adalah STANDAR DEVIASI [m].
%   - Turunan error untuk sliding surface sigma = a*e + b*edot:
%       'encoder' : edot = rdot - v (kecepatan dari state / encoder roda, no-slip)
%                   -> sama persis dengan FSTC nominal; noise hanya masuk lewat e.
%       'camera'  : edot = rdot - vhat, vhat = beda-hingga posisi TERUKUR pada
%                   instan sensor + LPF orde-1 (tauV). Noise masuk ke e dan edot
%                   (kasus terberat; konsisten dengan sistem yang hanya mengukur posisi).
%
% Metrik (dihitung dari trajektori SEJATI, bukan terukur):
%   - eRMS dan ||e||_max per paket
%   - clearance aktual minimum antar-footprint, g = max(gx, gy) seperti gapSampel /
%     cekKontinuEksak (negatif = penetrasi), pada pasangan yang sama-sama aktif:
%       jendela "tiba"     : t >= tstart dan paket belum tiba di sel keluar
%       jendela "terjadwal": tstart <= t <= tstart + tf
%   - pelanggaran margin (clearance <= gamma*(diag_i+diag_j)) dan kontak (clearance <= 0)
%   - energi
%
% Jadwal dibaca dari Validation_Results_rev.mat (lihat SRC.*).
% Dengan mode 'encoder', sigma = 0 dan holdBeforeStart = true, hasil setara
% dengan simulasiFSTC_multi (F_FSTC_Actual.csv) untuk run yang sama.
% Mode utama untuk naskah: 'camera' (paket hanya diukur posisinya oleh kamera;
% kecepatan untuk suku b*edot diestimasi dari posisi terukur).

clear; close all; clc;
clear global;

%% ======= FIS =======
fis  = readfis('sugenotype1_FTSC.fis');   % FSTC sliding surface SISO

%% ======= SUMBER JADWAL =======
SRC.resultFile = '';            % path Validation_Results_rev.mat Scenario IV ('' = dialog)
SRC.method     = 'GWO-CG';      % metode yang jadwalnya diuji
SRC.select     = 'minActGap';   % 'minActGap' : clearance aktual FSTC nominal terkecil (F_FSTC_Actual.csv)
                                % 'minRefGap' : clearance referensi terkecil (F_FSTC_Actual.csv)
                                % 'median'    : run dengan makespan median (run representatif)
                                % 'run'       : nomor run ditentukan di SRC.run
SRC.run        = 1;
SRC.csvFile    = '';            % path F_FSTC_Actual CSV; '' = cari di <folder .mat>\Poin1, lalu dialog bila tidak ada

%% ======= KONFIGURASI UJI NOISE =======
NZ.sigmaList = [0 0.005 0.01 0.02 0.03]; % [m] std dev noise posisi per sumbu
NZ.nSeed     = 30;                       % jumlah seed MAKSIMUM per level sigma (>0)
NZ.autoSeed  = true;                     % true: nSeed dikurangi otomatis agar sapuan muat dalam timeBudget
NZ.timeBudget_min = 50;                  % [menit] anggaran waktu sapuan (sisa ~10 menit untuk run detail)
NZ.nSeedMin  = 10;                       % batas bawah seed bila autoSeed aktif
NZ.seed0     = 1;                        % seed = seed0 + s - 1
NZ.Ts        = 0.01;                     % [s] periode sensor posisi (ZOH)
NZ.velModes  = {'camera'};               % mode turunan error: {'camera'} (utama) atau {'encoder','camera'}
NZ.tauV      = 0.03;                     % [s] konstanta waktu LPF estimasi kecepatan (mode camera)
NZ.gamma     = 0.10;                     % safety factor margin (x diagonal footprint)
NZ.Ttail     = 1.0;                      % [s] waktu tambahan setelah makespan agar paket terakhir sempat tiba
NZ.holdBeforeStart = true;              % true: referensi diam sebelum tstart (sama dgn simulasiFSTC_multi)

RUN_SWEEP   = true;      % true: sapuan sigma x seed x mode (tanpa animasi)
SHOW.sigma  = 0.01;      % run tunggal untuk plot detail & animasi
SHOW.seed   = 1;
SHOW.vel    = 'camera';
DO_PLOTS    = true;
DO_ANIM     = true;
OUT_PREFIX  = 'noise_FSTC_thr2_tv03';             % nama file output: noise_FSTC_<scen>_<metode>_run<NN>_*

%% ================= SUMBER JADWAL: Validation_Results_rev.mat =================
% Jadwal (tstart, vscale) dan path Q-learning dibaca langsung dari hasil
% validasi_statistik_rev.m (50 run), bukan dari angka hardcode dokumen Word.
if isempty(SRC.resultFile)
    [fSel, pSel] = uigetfile('*.mat', 'Pilih Validation_Results_rev.mat (Scenario IV)');
    if isequal(fSel, 0), error('File hasil tidak dipilih.'); end
    SRC.resultFile = fullfile(pSel, fSel);
end
Sres  = load(SRC.resultFile);
hasil = Sres.hasil;
iMeth = find(strcmp(Sres.methodKeys, SRC.method), 1);
if isempty(iMeth), error('Metode %s tidak ada di methodKeys.', SRC.method); end
nRunOpt = size(Sres.infoAll, 1);
csvF    = fullfile(fileparts(SRC.resultFile), 'Poin1', 'F_FSTC_Actual.csv');

switch SRC.select
    case {'minActGap','minRefGap'}
        if ~isempty(SRC.csvFile)
            csvF = SRC.csvFile;
        end
        if ~exist(csvF, 'file')
            % cari varian nama, mis. F_FSTC_Actual_ScenIV.csv, di subfolder Poin1
            cand = dir(fullfile(fileparts(SRC.resultFile), 'Poin1', 'F_FSTC_Actual*.csv'));
            if numel(cand) == 1
                csvF = fullfile(cand(1).folder, cand(1).name);
            end
        end
        if ~exist(csvF, 'file')
            fprintf('F_FSTC_Actual.csv tidak ada di %s\n  -> pilih file CSV-nya lewat dialog.\n', csvF);
            [fC, pC] = uigetfile('*.csv', 'Pilih F_FSTC_Actual CSV (hasil analisis_keselamatan_poin1, skenario yang sama)', ...
                fileparts(SRC.resultFile));
            if isequal(fC, 0), error('File F_FSTC_Actual tidak dipilih.'); end
            csvF = fullfile(pC, fC);
        end
        fprintf('Membaca %s\n', csvF);
        Tsel = readtable(csvF);
        % --- cek bahwa CSV berasal dari .mat yang sama ---
        if height(Tsel) ~= nRunOpt
            warning('Jumlah baris CSV (%d) berbeda dengan jumlah run di .mat (%d). Pastikan file berasal dari folder hasil yang sama.', ...
                height(Tsel), nRunOpt);
        end
        if ismember('Makespan', Tsel.Properties.VariableNames) && isfield(Sres, 'makespanMatrix')
            dMs = max(abs(Tsel.Makespan(:) - Sres.makespanMatrix(Tsel.Run, iMeth)));
            if dMs > 1e-6
                error('Makespan di CSV tidak cocok dengan .mat (selisih maks %.4g s): CSV dan .mat berasal dari run yang berbeda.', dMs);
            end
            fprintf('  Cek kecocokan CSV vs .mat: makespan identik untuk %d run.\n', height(Tsel));
        end
        if strcmp(SRC.select, 'minActGap'), col = 'MinActGapArr_cm'; else, col = 'MinRefGap_cm'; end
        [~, kSel] = min(Tsel.(col));
        runSel = Tsel.Run(kSel);
        fprintf('Jadwal dipilih: run %d (%s terkecil = %.2f cm dari %d run)\n', ...
            runSel, col, Tsel.(col)(kSel), height(Tsel));
        fprintf('  Nilai F_FSTC_Actual untuk run ini: MinRefGap = %.2f cm, MinActGapArr = %.2f cm\n', ...
            Tsel.MinRefGap_cm(kSel), Tsel.MinActGapArr_cm(kSel));
    case 'median'
        msp = Sres.makespanMatrix(:, iMeth);
        [~, runSel] = min(abs(msp - median(msp)));
        fprintf('Jadwal dipilih: run %d (makespan median = %.3f s)\n', runSel, msp(runSel));
    case 'run'
        runSel = SRC.run;
        fprintf('Jadwal dipilih: run %d (ditentukan pengguna)\n', runSel);
    otherwise
        error('SRC.select tidak dikenal: %s', SRC.select);
end
info = Sres.infoAll{runSel, iMeth};

N        = hasil.n;
sizes    = hasil.sizes(:).';
tstart   = info.tstart(:).';
vscale   = info.vscale(:).';
makespan = info.makespan;
PathCell = hasil.paths;                      % path Q-learning mentah, indeks sel [kolom baris]
if isfield(Sres, 'grid_size')
    grid_size = Sres.grid_size(:).';
else
    allP = vertcat(PathCell{:});
    grid_size = max(allP, [], 1);            % hanya untuk plot
end
if isfield(Sres, 'scen'), scenName = char(Sres.scen); else, scenName = 'scen'; end
OUT_PREFIX = sprintf('%s_%s_%s_run%02d', OUT_PREFIX, scenName, strrep(SRC.method,'-',''), runSel);

%% ================= KONFIGURASI PAKET =================
cfg.S.nmod = 1; cfg.S.m = 1.0; cfg.S.w = 22; cfg.S.h = 22;
cfg.M.nmod = 2; cfg.M.m = 2.0; cfg.M.w = 42; cfg.M.h = 22;

Pcg = cell(1,N);
for k = 1:N
    switch sizes(k)
        case 3, Pcg{k} = 'M';
        case 1, Pcg{k} = 'S';
        otherwise, error('Ukuran paket P%d = %d tidak dikenal (gunakan 1=S atau 3=M).', k, sizes(k));
    end
end

for k = 1:N
    tip    = Pcg{k};
    pk(k).nmod = cfg.(tip).nmod; %#ok<SAGROW>
    pk(k).m    = cfg.(tip).m;
    pk(k).w    = cfg.(tip).w;
    pk(k).h    = cfg.(tip).h;
    pk(k).tip  = tip;
end

fprintf('=== Konfigurasi Paket (Scenario IV) ===\n');
for k = 1:N
    fprintf('  P%-2d: tipe=%s  m=%.1fkg  ukuran=%dx%d cm  nmod=%d\n', ...
        k, pk(k).tip, pk(k).m, pk(k).w, pk(k).h, pk(k).nmod);
end

%% ================= PARAMETER SISTEM =================
p = struct();
p.N = N;

% Motor DC
p.rW   = 0.048;
p.IW   = 4.5e-5;
p.zeta = 0.3;
p.Ra   = 1e-1;
p.La   = 1e-3;
p.Kb   = 4.5e-2;
p.Kt   = 7e-2;
p.mu   = 98.0;
p.Vsat = 12;
p.u_sat = 30;
p.doneThresh = 0.02;

% Matriks 4-roda
p.B = [-sqrt(2)/2, -sqrt(2)/2, +sqrt(2)/2, +sqrt(2)/2;
       +sqrt(2)/2, -sqrt(2)/2, -sqrt(2)/2, +sqrt(2)/2];
ang  = deg2rad([45 135 225 315]);
p.C  = [-sin(ang(1)) cos(ang(1));
        -sin(ang(2)) cos(ang(2));
        -sin(ang(3)) cos(ang(3));
        -sin(ang(4)) cos(ang(4))] / 2;
p.Twheel = p.B.';

% Grid FOCC
p.cellcol = grid_size(1); p.cellrow = grid_size(2);

% Safe distance FICA
p.lcc = 0.47;

% FSTC sliding surface gains
p.ax = 3; p.bx = 0.2;
p.ay = 3; p.by = 0.2;

% Simpan pk ke p untuk akses di ODE
p.pk = pk;

% Matriks agregat (dihitung sekali)
p.M1 = (p.IW  /p.rW^2)*(p.B*p.C);
p.D1 = (p.zeta/p.rW^2)*(p.B*p.C);
p.Gi = (p.Kt  /p.rW  )* p.B;

%% ================= GRID UNTUK PLOT =================
cell_col = p.cellcol; cell_row = p.cellrow;
xW = zeros(cell_col, cell_row, 4);
yW = zeros(cell_col, cell_row, 4);
for i = 1:cell_col
    for j = 1:cell_row
        xW(i,j,1)=15+((i-1)*20); yW(i,j,1)=5+((j-1)*20);
        xW(i,j,2)=15+((i-1)*20); yW(i,j,2)=15+((j-1)*20);
        xW(i,j,3)=5+((i-1)*20);  yW(i,j,3)=15+((j-1)*20);
        xW(i,j,4)=5+((i-1)*20);  yW(i,j,4)=5+((j-1)*20);
    end
end
p.xWi = xW; p.yWi = yW;

%% ================= PATH & WAKTU =================
Tf_sim   = makespan;                     % makespan jadwal terpilih (+ NZ.Ttail di simulasi)
p.Tf_sim = Tf_sim;

pathM = cell(1,N);
for i = 1:N
    pathM{i} = (20*PathCell{i} - 10)/100;          % [m], pusat sel
end

p.StartX = zeros(1,N); p.StartY = zeros(1,N);
p.EndX   = zeros(1,N); p.EndY   = zeros(1,N);
for i = 1:N
    p.StartX(i) = pathM{i}(1,1);   p.StartY(i) = pathM{i}(1,2);
    p.EndX(i)   = pathM{i}(end,1); p.EndY(i)   = pathM{i}(end,2);
end

Lpath = zeros(1,N);
for i = 1:N
    Lpath(i) = sum(sqrt(sum(diff(pathM{i},1,1).^2,2))) * 100;   % [cm]
end

% tf = (L/40)/vscale  (sama dengan Tnom/vscale di optimizer, vNom = 40 cm/s)
p.tf     = (Lpath / 40) ./ vscale;
p.tDelay = tstart;
p.holdBeforeStart = NZ.holdBeforeStart;

ref_xy = cell(1,N); ref_d1 = cell(1,N); XYref = cell(1,N);
for i = 1:N
    [ref_xy{i}, ref_d1{i}, XYref{i}] = make_polyline_ref(pathM{i}, p.tf(i));
end

fprintf('\n=== Jadwal %s run %d (tf = (L/40)/vscale) ===\n', SRC.method, runSel);
fprintf('  Paket  tipe  L[cm]    tstart   vscale   tf[s]    finish[s]  finish_opt[s]\n');
for i = 1:N
    finOpt = NaN;
    if isfield(info, 'finish'), finOpt = info.finish(i); end
    fprintf('  P%-4d  %-4d  %7.2f  %6.3f   %6.3f   %6.3f   %7.3f    %7.3f\n', ...
        i, sizes(i), Lpath(i), tstart(i), vscale(i), p.tf(i), tstart(i)+p.tf(i), finOpt);
    if ~isnan(finOpt) && abs(tstart(i)+p.tf(i) - finOpt) > 0.01
        warning('finish P%d (%.3f s) berbeda dari optimizer (%.3f s): cek konvensi Tnom.', ...
            i, tstart(i)+p.tf(i), finOpt);
    end
end
fprintf('  Makespan = %.3f s, simulasi sampai %.3f s\n', Tf_sim, Tf_sim + NZ.Ttail);

fprintf('\n=== %d Paket FSTC (uji noise) ===\n', N);
for k = 1:N
    fprintf('  P%-2d (%s): start=(%.2f,%.2f)  end=(%.4f,%.4f)\n', ...
        k, pk(k).tip, p.StartX(k), p.StartY(k), p.EndX(k), p.EndY(k));
end

%% ================= DATA FOOTPRINT & PASANGAN =================
p.wcm  = [pk.w].';  p.hcm = [pk.h].';          % [cm], kolom
p.diag = hypot(p.wcm, p.hcm);                  % [cm]
[pI, pJ] = find(triu(true(N), 1));             % 45 pasangan
p.pI = pI; p.pJ = pJ;
p.margPair = NZ.gamma * (p.diag(pI) + p.diag(pJ));   % [cm] margin per pasangan
fprintf('\nMargin pasangan (gamma=%.2f): S-S=%.2f cm, S-M=%.2f cm, M-M=%.2f cm\n', NZ.gamma, ...
    NZ.gamma*2*hypot(22,22), NZ.gamma*(hypot(22,22)+hypot(42,22)), NZ.gamma*2*hypot(42,22));

%% =====================================================================
%% ================= SAPUAN NOISE (sigma x seed x mode) ================
%% =====================================================================
if RUN_SWEEP
    runs = struct([]);
    nTot = 0;
    for m = 1:numel(NZ.velModes)
        for s = 1:numel(NZ.sigmaList)
            nTot = nTot + (NZ.sigmaList(s) > 0)*NZ.nSeed + (NZ.sigmaList(s) == 0);
        end
    end
    fprintf('\n=== Sapuan noise: maks. %d simulasi ===\n', nTot);
    cnt = 0; tSweep = tic;
    nSeedEff = NZ.nSeed;
    pkgRows  = struct([]);
    if NZ.autoSeed && NZ.sigmaList(1) ~= 0
        warning('autoSeed butuh sigmaList(1) = 0 sebagai run pengukur waktu; autoSeed dimatikan.');
        NZ.autoSeed = false;
    end
    for m = 1:numel(NZ.velModes)
        vm = NZ.velModes{m};
        for s = 1:numel(NZ.sigmaList)
            sg = NZ.sigmaList(s);
            if sg == 0, nS = 1; else, nS = nSeedEff; end   % sigma=0 deterministik
            for r = 1:nS
                seed = NZ.seed0 + r - 1;
                R = sim_fstc_noise(p, ref_xy, ref_d1, fis, sg, seed, vm, NZ, false);
                cnt = cnt + 1;
                row = struct('velSrc', vm, 'sigma_cm', sg*100, 'seed', seed, ...
                    'eRMS_mean_cm', mean(R.eRMS)*100, 'eRMS_worst_cm', max(R.eRMS)*100, ...
                    'emax_cm', max(R.emax)*100, 'emax_pkg', R.emaxPkg, ...
                    'clMin_arr_cm', R.clMinA, 'clMin_arr_pair', sprintf('P%d-P%d', pI(R.clPairA), pJ(R.clPairA)), 'clMin_arr_t', R.clTimeA, ...
                    'slackMin_arr_cm', R.slackMinA, ...
                    'clMin_sch_cm', R.clMinS, 'slackMin_sch_cm', R.slackMinS, ...
                    'marginViol_arr', R.nMarginA > 0, 'marginViolSteps_arr', R.nMarginA, ...
                    'contact_arr', R.nContactA > 0, 'contact_sch', R.nContactS > 0, ...
                    'nNotArrived', sum(isnan(R.tArrive)), 'E_J', R.E);
                if isempty(runs), runs = row; else, runs(end+1) = row; end %#ok<AGROW>

                % ---- baris per paket (untuk analisis tipe paket & v_scale) ----
                for q = 1:N
                    prow = struct('velSrc', vm, 'sigma_cm', sg*100, 'seed', seed, 'pkg', q, ...
                        'type', pk(q).tip, 'vscale', vscale(q), 'tstart', tstart(q), ...
                        'eRMS_cm', R.eRMS(q)*100, 'emax_cm', R.emax(q)*100, 'tArrive', R.tArrive(q));
                    if isempty(pkgRows), pkgRows = prow; else, pkgRows(end+1) = prow; end %#ok<AGROW>
                end

                el = toc(tSweep);
                % ---- autoSeed: setelah run pertama (sigma=0), sesuaikan jumlah seed ----
                if cnt == 1 && NZ.autoSeed
                    nNZ   = sum(NZ.sigmaList > 0) * numel(NZ.velModes);
                    nZero = numel(NZ.velModes) - 1;
                    sisa  = NZ.timeBudget_min*60 - el - nZero*el;
                    nSeedEff = floor(sisa / (el * nNZ));
                    nSeedEff = max(NZ.nSeedMin, min(NZ.nSeed, nSeedEff));
                    nTot = numel(NZ.velModes) + nNZ*nSeedEff;
                    fprintf('  autoSeed: %.1f s/run -> nSeed = %d, total %d run, perkiraan %.1f menit\n', ...
                        el, nSeedEff, nTot, el*nTot/60);
                end
                fprintf('  [%3d/%3d] %-7s sigma=%4.1f cm seed=%2d | eRMS=%.2f cm emax=%.2f cm clMin=%.2f cm slack=%+.2f cm | ETA %.1f min\n', ...
                    cnt, nTot, vm, sg*100, seed, row.eRMS_mean_cm, row.emax_cm, ...
                    R.clMinA, R.slackMinA, el/cnt*(nTot-cnt)/60);
            end
        end
    end

    T_runs = struct2table(runs(:));
    writetable(T_runs, [OUT_PREFIX '_runs.csv']);
    T_pkg  = struct2table(pkgRows(:));
    writetable(T_pkg, [OUT_PREFIX '_perPackage.csv']);

    %% ---- Ringkasan per (mode, sigma) ----
    S = struct([]);
    for m = 1:numel(NZ.velModes)
        for s = 1:numel(NZ.sigmaList)
            sel = strcmp(T_runs.velSrc, NZ.velModes{m}) & abs(T_runs.sigma_cm - NZ.sigmaList(s)*100) < 1e-9;
            Tm  = T_runs(sel,:);
            row = struct('velSrc', NZ.velModes{m}, 'sigma_cm', NZ.sigmaList(s)*100, 'nRun', height(Tm), ...
                'eRMS_mean_cm', mean(Tm.eRMS_mean_cm), 'eRMS_sd_cm', std(Tm.eRMS_mean_cm), ...
                'emax_mean_cm', mean(Tm.emax_cm), 'emax_sd_cm', std(Tm.emax_cm), 'emax_worst_cm', max(Tm.emax_cm), ...
                'clMin_mean_cm', mean(Tm.clMin_arr_cm), 'clMin_sd_cm', std(Tm.clMin_arr_cm), ...
                'clMin_worst_cm', min(Tm.clMin_arr_cm), 'clMinSch_worst_cm', min(Tm.clMin_sch_cm), ...
                'slackMin_worst_cm', min(Tm.slackMin_arr_cm), ...
                'nMarginViol', sum(Tm.marginViol_arr), 'nContact', sum(Tm.contact_arr), ...
                'nContactSch', sum(Tm.contact_sch), 'nNotArrived', sum(Tm.nNotArrived), ...
                'E_mean_J', mean(Tm.E_J), 'E_sd_J', std(Tm.E_J));
            if isempty(S), S = row; else, S(end+1) = row; end %#ok<AGROW>
        end
    end
    T_sum = struct2table(S(:));
    writetable(T_sum, [OUT_PREFIX '_summary.csv']);
    save([OUT_PREFIX '_results.mat'], 'T_runs', 'T_sum', 'T_pkg', 'NZ', 'nSeedEff', 'tstart', 'vscale', 'sizes', 'SRC', 'runSel');

    fprintf('\n=== RINGKASAN UJI NOISE (%s, %s run %d, Ts=%.0f ms, gamma=%.2f) ===\n', scenName, SRC.method, runSel, NZ.Ts*1000, NZ.gamma);
    fprintf('%-8s %6s %4s | %13s | %13s %7s | %13s %7s | %6s %6s %6s | %8s\n', ...
        'mode','sig[cm]','n','eRMS[cm]','emax[cm]','worst','clMin[cm]','worst','margin','kontak','blmTiba','E[J]');
    for q = 1:height(T_sum)
        fprintf('%-8s %6.1f %4d | %5.2f ± %5.2f | %5.2f ± %5.2f %7.2f | %5.2f ± %5.2f %7.2f | %3d/%-2d %3d/%-2d %6d | %8.1f\n', ...
            T_sum.velSrc{q}, T_sum.sigma_cm(q), T_sum.nRun(q), ...
            T_sum.eRMS_mean_cm(q), T_sum.eRMS_sd_cm(q), ...
            T_sum.emax_mean_cm(q), T_sum.emax_sd_cm(q), T_sum.emax_worst_cm(q), ...
            T_sum.clMin_mean_cm(q), T_sum.clMin_sd_cm(q), T_sum.clMin_worst_cm(q), ...
            T_sum.nMarginViol(q), T_sum.nRun(q), T_sum.nContact(q), T_sum.nRun(q), ...
            T_sum.nNotArrived(q), T_sum.E_mean_J(q));
    end
    fprintf('Total waktu sapuan: %.1f menit\n', toc(tSweep)/60);

    %% ---- Plot sapuan ----
    if DO_PLOTS
        mk = {'o-','s--','^-.','d:'};
        figure('Name','Sapuan noise FSTC Scenario IV','Color','w','Position',[100 100 1100 420]);
        subplot(1,2,1); hold on; grid on; box on;
        for m = 1:numel(NZ.velModes)
            sel = strcmp(T_sum.velSrc, NZ.velModes{m});
            errorbar(T_sum.sigma_cm(sel), T_sum.emax_mean_cm(sel), T_sum.emax_sd_cm(sel), mk{m}, ...
                'LineWidth',1.6,'MarkerSize',7,'DisplayName',[NZ.velModes{m} ' (mean ± sd)']);
            plot(T_sum.sigma_cm(sel), T_sum.emax_worst_cm(sel), mk{m}, 'LineWidth',1.0, ...
                'MarkerFaceColor','auto','DisplayName',[NZ.velModes{m} ' (worst)']);
        end
        xlabel('\sigma_{noise} [cm]'); ylabel('||e||_{max} [cm]');
        title('Max tracking error'); legend('Location','northwest');
        set(gca,'FontSize',12);
        subplot(1,2,2); hold on; grid on; box on;
        for m = 1:numel(NZ.velModes)
            sel = strcmp(T_sum.velSrc, NZ.velModes{m});
            errorbar(T_sum.sigma_cm(sel), T_sum.clMin_mean_cm(sel), T_sum.clMin_sd_cm(sel), mk{m}, ...
                'LineWidth',1.6,'MarkerSize',7,'DisplayName',[NZ.velModes{m} ' (mean ± sd)']);
            plot(T_sum.sigma_cm(sel), T_sum.clMin_worst_cm(sel), mk{m}, 'LineWidth',1.0, ...
                'MarkerFaceColor','auto','DisplayName',[NZ.velModes{m} ' (worst)']);
        end
        yline(0,'k-','contact','LineWidth',1.2,'HandleVisibility','off');
        yline(min(p.margPair),'k:','min. margin','LineWidth',1.2,'HandleVisibility','off');
        xlabel('\sigma_{noise} [cm]'); ylabel('min. clearance [cm]');
        title('Minimum inter-package clearance'); legend('Location','southwest');
        set(gca,'FontSize',12);
        saveas(gcf, [OUT_PREFIX '_sweep.png']);
    end
end

%% =====================================================================
%% ================= RUN TUNGGAL: PLOT DETAIL & ANIMASI =================
%% =====================================================================
fprintf('\n=== Run tunggal: mode=%s, sigma=%.1f cm, seed=%d ===\n', SHOW.vel, SHOW.sigma*100, SHOW.seed);
R = sim_fstc_noise(p, ref_xy, ref_d1, fis, SHOW.sigma, SHOW.seed, SHOW.vel, NZ, true);
t = R.t; X = R.X; tE = t(1:end-1);
idxX = (0:N-1)*10 + 1;
idxY = (0:N-1)*10 + 2;

fprintf('=== eRMS sejati [m] (||e||max [m]) ===\n');
for i = 1:N
    fprintf('  P%-2d = %.4f  (%.4f)  tiba=%.3f s\n', i, R.eRMS(i), R.emax(i), R.tArrive(i));
end
fprintf('  Rata-rata eRMS = %.4f m,  ||e||max terbesar = %.4f m (P%d)\n', mean(R.eRMS), max(R.emax), R.emaxPkg);
fprintf('Clearance min (jendela tiba)     = %.2f cm  pasangan P%d-P%d, t=%.3f s, slack thd margin = %+.2f cm\n', ...
    R.clMinA, pI(R.clPairA), pJ(R.clPairA), R.clTimeA, R.slackMinA);
fprintf('Clearance min (jendela terjadwal) = %.2f cm\n', R.clMinS);
fprintf('Langkah dgn pelanggaran margin   = %d,  langkah dgn kontak = %d\n', R.nMarginA, R.nContactA);
fprintf('Energi = %.4f J (%.8f Wh)\n', R.E, R.E/3600);

fprintf('\n=== Posisi akhir vs target ===\n');
for i = 1:N
    dEnd = hypot(X(end,idxX(i))-p.EndX(i), X(end,idxY(i))-p.EndY(i));
    fprintf('  P%-2d = (%.4f,%.4f)  target=(%.4f,%.4f)  |d|=%.4f m\n', ...
        i, X(end,idxX(i)), X(end,idxY(i)), p.EndX(i), p.EndY(i), dEnd);
end

clr_trail = [1 0 0; 0 0 1; 0 0.4 0; 1 0.5 0; 1 0 1; 0 1 1;  ...
             0.5 0 0.5;  0.9 0.8 0; 0 0.5 0.5; 0.6 0.3 0];
clr_trail = clr_trail(1:N,:);
lbl = cell(1,N);
for i = 1:N, lbl{i} = sprintf('P%d (%s)', i, pk(i).tip); end
xmax = p.cellcol*20; ymax = p.cellrow*20;
ttl  = sprintf('FSTC, \\sigma = %.1f cm (%s)', SHOW.sigma*100, SHOW.vel);

if DO_PLOTS

    %% PLOT 1: LINTASAN
    figure('Name','Lintasan 10 Paket FSTC + noise');
    hold on; grid off; axis equal;
    draw_grid(p, xW, yW);
    for i = 1:N
        plot(XYref{i}(:,1)*100, XYref{i}(:,2)*100, 'k--', 'LineWidth',1, 'HandleVisibility','off');
    end
    hTraj = gobjects(1,N);
    for i = 1:N
        hTraj(i) = plot(X(:,idxX(i))*100, X(:,idxY(i))*100, 'Color', clr_trail(i,:), ...
            'LineWidth',1.5, 'DisplayName', sprintf('P%d',i));
        plot(p.EndX(i)*100, p.EndY(i)*100, 'o', 'Color', clr_trail(i,:), ...
            'MarkerFaceColor', clr_trail(i,:), 'MarkerSize', 8+2*(pk(i).nmod==2), 'HandleVisibility','off');
    end
    xlim([-10 xmax+10]); ylim([-10 ymax+10]);
    xlabel('x [cm]'); ylabel('y [cm]'); title(ttl);
    legend(hTraj, 'Location','bestoutside');

    %% PLOT 2: ERROR SEJATI vs TERUKUR
    figure('Name','Tracking error FSTC + noise');
    for k = 1:N
        subplot(N,2,2*k-1); hold on; grid on;
        plot(tE, R.ExM(:,k)*100, 'Color', [0.7 0.7 0.7], 'LineWidth',0.5);
        plot(tE, R.Ex(:,k)*100,  'Color', clr_trail(k,:), 'LineWidth',1.5);
        yline(0,'k--','HandleVisibility','off');
        ylabel(sprintf('e_x %s', lbl{k}));
        if k==1, title('e_x [cm] (abu-abu: terukur, warna: sejati)'); end
        if k==N, xlabel('t [s]'); end
        subplot(N,2,2*k); hold on; grid on;
        plot(tE, R.EyM(:,k)*100, 'Color', [0.7 0.7 0.7], 'LineWidth',0.5);
        plot(tE, R.Ey(:,k)*100,  'Color', clr_trail(k,:), 'LineWidth',1.5);
        yline(0,'k--','HandleVisibility','off');
        ylabel(sprintf('e_y %s', lbl{k}));
        if k==1, title('e_y [cm] (abu-abu: terukur, warna: sejati)'); end
        if k==N, xlabel('t [s]'); end
    end

    %% PLOT 3: CLEARANCE
    figure('Name','Clearance minimum antar-paket','Color','w');
    hold on; grid on; box on;
    plot(tE, R.clTrace, 'b', 'LineWidth',1.6, 'DisplayName','min. clearance (active pairs)');
    plot(tE, R.slackTrace, 'r--', 'LineWidth',1.2, 'DisplayName','min. clearance - margin');
    yline(0,'k-','LineWidth',1.2,'HandleVisibility','off');
    xlabel('t [s]'); ylabel('[cm]'); title(ttl); legend('Location','best');
    set(gca,'FontSize',12);

    %% PLOT 4: DAYA
    figure('Name','Daya konsumsi FSTC + noise');
    hold on; grid on;
    plot(tE, R.PTOT,'b','LineWidth',1.8);
    xlabel('t [s]'); ylabel('P [W]');
    title(sprintf('Daya total — Energi = %.3f J', R.E));
end

%% ================= ANIMASI =================
if DO_ANIM
    figure('Name','Animasi 10 Paket FSTC + noise');
    hold on; grid off; axis equal;
    xlim([-10 xmax+10]); ylim([-10 ymax+10]);
    draw_grid(p, xW, yW);
    for i = 1:N
        plot(XYref{i}(:,1)*100, XYref{i}(:,2)*100, 'k--', 'LineWidth',1);
        plot(p.EndX(i)*100, p.EndY(i)*100, 'o', 'Color', clr_trail(i,:), ...
            'MarkerFaceColor', clr_trail(i,:), 'MarkerSize', 8+4*(pk(i).nmod==2));
    end
    xP0 = X(1,idxX) * 100;
    yP0 = X(1,idxY) * 100;
    hp = gobjects(1,N); htrail = gobjects(1,N); hlbl = gobjects(1,N);
    for k = 1:N
        hp(k) = rectangle('Position',[xP0(k)-pk(k).w/2, yP0(k)-pk(k).h/2, pk(k).w, pk(k).h], ...
            'EdgeColor', clr_trail(k,:), 'LineWidth',2.5);
        htrail(k) = animatedline('Color', clr_trail(k,:), 'LineWidth',2);
        hlbl(k) = text(xP0(k), yP0(k)-5, sprintf('#%d',k), ...
            'Color','k','FontSize',9,'FontWeight','bold','HorizontalAlignment','center');
    end
    xlabel('x (cm)'); ylabel('y (cm)'); title(['Animasi ' ttl]);
    endX = p.EndX*100; endY = p.EndY*100;
    set(gcf,'KeyPressFcn',@(src,evt) setappdata(src,'lastKey',evt.Key));
    setappdata(gcf,'lastKey','');
    isPaused = false;
    arrived = false(1,N);
    for i = 1:10:size(X,1)
        for k = 1:N
            xPk = X(i,idxX(k))*100;
            yPk = X(i,idxY(k))*100;
            addpoints(htrail(k), xPk, yPk);
            set(hp(k),  'Position',[xPk-pk(k).w/2, yPk-pk(k).h/2, pk(k).w, pk(k).h]);
            set(hlbl(k),'Position',[xPk, yPk-5, 0]);
            if ~arrived(k) && hypot(xPk-endX(k), yPk-endY(k)) <= p.doneThresh*100
                arrived(k) = true;
                set(hp(k), 'LineStyle', '--');
            end
        end
        drawnow;
        key = getappdata(gcf,'lastKey');
        if strcmp(key,'space')
            setappdata(gcf,'lastKey','');
            isPaused = ~isPaused;
            if isPaused
                fprintf('Paused at i = %d (t = %.3f s) — tekan [spasi] untuk lanjut\n', i, t(i));
            end
        end
        while isPaused
            drawnow; pause(0.05);
            key = getappdata(gcf,'lastKey');
            if strcmp(key,'space')
                setappdata(gcf,'lastKey','');
                isPaused = false;
            end
        end
    end
    fprintf('Animasi selesai.\n');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ================= SIMULASI SATU RUN (Euler 1 ms) =================
function R = sim_fstc_noise(p, ref_xy, ref_d1, fis, sigma, seed, velSrc, NZ, keepLog)
    N    = p.N;
    dt   = 1e-3;
    Tsim = p.Tf_sim + NZ.Ttail;
    Nt   = floor(Tsim/dt) + 1;
    useCam = strcmpi(velSrc, 'camera');
    if ~useCam && ~strcmpi(velSrc, 'encoder')
        error('velSrc harus ''encoder'' atau ''camera''.');
    end

    % ---- Noise: pra-bangkit, independen per paket & sumbu, ZOH tiap NZ.Ts ----
    % Bilangan acak standar yang sama untuk seed yang sama (common random numbers),
    % sehingga level sigma dan mode berbeda dapat dibandingkan berpasangan.
    rng(seed, 'twister');
    Ns       = ceil(Tsim/NZ.Ts) + 2;
    noiseArr = sigma * randn(2, N, Ns);

    % ---- State awal: [xp yp vx vy exp eyp i(4)] per paket ----
    x = zeros(10*N,1);
    for i = 1:N
        b   = (i-1)*10;
        xi0 = [p.StartX(i); p.StartY(i)];
        ri0 = ref_xy{i}(0);
        x(b+(1:10)) = [xi0; 0; 0; ri0(1)-xi0(1); ri0(2)-xi0(2); zeros(4,1)];
    end
    idxX = (0:N-1).'*10 + 1;
    idxY = (0:N-1).'*10 + 2;

    % ---- Estimator kecepatan (mode camera) ----
    alphaV = NZ.Ts/(NZ.tauV + NZ.Ts);
    vhat   = zeros(2,N);
    xmPrev = [];
    kSlast = 0;

    % ---- Log ----
    Ex = zeros(Nt-1,N); Ey = Ex; ExM = Ex; EyM = Ex;
    PTOT = zeros(Nt-1,1);
    clTrace = nan(Nt-1,1); slackTrace = nan(Nt-1,1);
    if keepLog, X = zeros(Nt, 10*N); X(1,:) = x.'; end

    % ---- Metrik keselamatan ----
    pI = p.pI; pJ = p.pJ; marg = p.margPair;
    wsum = (p.wcm(pI) + p.wcm(pJ))/2;
    hsum = (p.hcm(pI) + p.hcm(pJ))/2;
    tEnd0  = p.tDelay(:);
    tEnd1  = p.tDelay(:) + p.tf(:);
    arrived  = false(N,1);
    tArrive  = nan(N,1);
    clMinA = inf; clPairA = NaN; clTimeA = NaN; slackMinA = inf;
    clMinS = inf; slackMinS = inf;
    nMarginA = 0; nContactA = 0; nContactS = 0;

    for k = 1:Nt-1
        tk = (k-1)*dt;
        px = x(idxX); py = x(idxY);                     % posisi sejati [m]

        % --- Sensor: noise ZOH + estimator kecepatan pada instan sampel ---
        kS = floor(tk/NZ.Ts + 1e-9) + 1;
        nz = noiseArr(:,:,kS);
        if kS ~= kSlast
            kSlast = kS;
            if useCam
                xm = [px.'; py.'] + nz;
                if ~isempty(xmPrev)
                    vd   = (xm - xmPrev)/NZ.Ts;
                    vhat = vhat + alphaV*(vd - vhat);
                end
                xmPrev = xm;
            end
        end

        % --- Status aktif & tiba (dari posisi sejati) ---
        started = tk >= tEnd0;
        dEnd    = hypot(px - p.EndX(:), py - p.EndY(:));
        newArr  = started & ~arrived & (dEnd <= p.doneThresh);
        tArrive(newArr) = tk;
        arrived = arrived | newArr;
        actA = started & ~arrived;                 % jendela "tiba"
        actS = started & (tk <= tEnd1);            % jendela "terjadwal"

        % --- Clearance antar-footprint [cm] ---
        % Definisi SAMA dengan gapSampel/cekKontinuEksak (F_FSTC_Actual.csv):
        %   g = max(gx, gy)  (celah sumbu pemisah; g <= 0 <=> footprint overlap/bersentuhan)
        % Pelanggaran margin: g <= gamma*(diag_i + diag_j)  (footprint diperbesar overlap)
        gx = abs(px(pI) - px(pJ))*100 - wsum;
        gy = abs(py(pI) - py(pJ))*100 - hsum;
        cl = max(gx, gy);

        pa = actA(pI) & actA(pJ);
        if any(pa)
            ca = cl(pa); sa = ca - marg(pa);
            [cmin, ii] = min(ca);
            clTrace(k) = cmin; slackTrace(k) = min(sa);
            if cmin < clMinA
                ia = find(pa); clMinA = cmin; clPairA = ia(ii); clTimeA = tk;
            end
            slackMinA = min(slackMinA, min(sa));
            nMarginA  = nMarginA  + any(sa <= 0);
            nContactA = nContactA + any(ca <= 0);
        end
        ps = actS(pI) & actS(pJ);
        if any(ps)
            cs = cl(ps);
            clMinS    = min(clMinS, min(cs));
            slackMinS = min(slackMinS, min(cs - marg(ps)));
            nContactS = nContactS + any(cs <= 0);
        end

        % --- Dinamika ---
        [dxk, eT, eM, Pk] = ode_fstc_noise(tk, x, ref_xy, ref_d1, p, fis, dt, nz, vhat, useCam);
        Ex(k,:) = eT(1,:); Ey(k,:) = eT(2,:);
        ExM(k,:) = eM(1,:); EyM(k,:) = eM(2,:);
        PTOT(k) = Pk;

        x = x + dt*dxk;
        if keepLog, X(k+1,:) = x.'; end
    end

    % ---- Ringkasan ----
    eN = sqrt(Ex.^2 + Ey.^2);
    R.eRMS = sqrt(mean(eN.^2, 1));                 % sama dgn definisi eRMS di kode asli
    R.emax = max(eN, [], 1);
    [~, R.emaxPkg] = max(R.emax);
    R.clMinA = clMinA; R.clPairA = clPairA; R.clTimeA = clTimeA; R.slackMinA = slackMinA;
    R.clMinS = clMinS; R.slackMinS = slackMinS;
    R.nMarginA = nMarginA; R.nContactA = nContactA; R.nContactS = nContactS;
    R.tArrive = tArrive.';
    tE  = (0:Nt-2).'*dt;
    R.E = trapz(tE, max(PTOT,0));
    if keepLog
        R.t = (0:Nt-1).'*dt; R.X = X;
        R.Ex = Ex; R.Ey = Ey; R.ExM = ExM; R.EyM = EyM; R.PTOT = PTOT;
        R.clTrace = clTrace; R.slackTrace = slackTrace;
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ================= ODE: N PAKET, FSTC + NOISE POSISI =================
function [dx, eT, eM, P_tot] = ode_fstc_noise(t, x, ref_xy, ref_d1, p, fis, dt, nz, vhat, useCam)
% State layout (10*N elemen), untuk paket i (b = (i-1)*10):
%   x(b+1:b+10) = [xp yp vx vy exp eyp i(4)]
% nz   : 2xN noise posisi saat ini [m]
% vhat : 2xN estimasi kecepatan dari posisi terukur (dipakai jika useCam)

    N    = p.N;
    dx   = zeros(10*N,1);
    eT   = zeros(2,N);      % error sejati   r - x
    eM   = zeros(2,N);      % error terukur  r - (x + n)
    edot = zeros(2,N);

    %% ---- Referensi & error ----
    for i = 1:N
        b  = (i-1)*10;
        xp = x(b+1); yp = x(b+2); vx = x(b+3); vy = x(b+4);
        if t < p.tDelay(i)
            tsc = 0;
        else
            tsc = map(t, p.tDelay(i), (p.tf(i)+p.tDelay(i)), 0, p.tf(i));
        end
        r = ref_xy{i}(tsc); rdot = ref_d1{i}(tsc);
        if p.holdBeforeStart && t < p.tDelay(i)
            rdot = [0; 0];       % paket menunggu: referensi diam (tanpa ini paket merayap ~3,5 cm)
        end
        eT(:,i) = [r(1)-xp;           r(2)-yp];
        eM(:,i) = [r(1)-(xp+nz(1,i)); r(2)-(yp+nz(2,i))];
        if useCam
            edot(:,i) = rdot - vhat(:,i);
        else
            edot(:,i) = rdot - [vx; vy];
        end
    end

    %% ---- FSTC: sliding surface -> FIS (satu panggilan untuk 2N input) ----
    sig = [p.ax*eM(1,:) + p.bx*edot(1,:);
           p.ay*eM(2,:) + p.by*edot(2,:)];
    sig = max(min(sig, 1), -1);
    u   = reshape(evalfis(fis, sig(:)), 2, N);      % urutan [x1;y1;x2;y2;...]
    u   = clamp_vec(u, -p.u_sat, p.u_sat);

    P_tot = 0;
    for i = 1:N
        b = (i-1)*10;
        vx = x(b+3); vy = x(b+4);
        exp_ = x(b+5); eyp = x(b+6); i_mod = x(b+7:b+10);

        %% ---- Tegangan roda ----
        V = clamp_vec(p.Twheel*u(:,i), -p.Vsat, p.Vsat);

        %% ---- Kecepatan sudut roda ----
        omega = (1/p.rW)*p.C*[vx;vy];

        %% ---- Dinamika arus motor ----
        di = (V - p.Ra*i_mod - p.Kb*omega)/p.La;

        %% ---- Dinamika mekanik paket ----
        nm    = p.pk(i).nmod;
        i_agg = nm*i_mod;
        Aeq   = p.pk(i).m*eye(2) + nm*p.M1;
        D1n   = nm*p.D1;
        a     = Aeq\(p.Gi*i_agg - (D1n + p.mu*eye(2))*[vx;vy]);

        %% ---- Daya ----
        P_tot = P_tot + nm*sum(abs(V.*i_mod));

        %% ---- State error sebelumnya (tidak dipakai kontroler; layout dipertahankan) ----
        d_exp = (eT(1,i)-exp_)/dt; d_eyp = (eT(2,i)-eyp)/dt;

        dx(b+(1:10)) = [vx; vy; a(1); a(2); d_exp; d_eyp; di];
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ================= HELPERS =================
function draw_grid(p, xW, yW)
    for ci = 1:p.cellcol
        for cj = 1:p.cellrow
            rectangle('Position',[(ci-1)*20,(cj-1)*20,20,20], ...
                'EdgeColor',[128 128 128]/255,'LineWidth',0.5);
        end
    end
    for w = 1:4
        scatter(reshape(xW(:,:,w),[],1), reshape(yW(:,:,w),[],1), 5, [0.8 0.8 0.8], ...
            'filled', 'HandleVisibility','off');
    end
end

function v = clamp_vec(v,a,b), v=max(a,min(b,v)); end

function [ref_xy,ref_d1,XYref_samp] = make_polyline_ref(PATH,Tf)
    PATH=double(PATH);
    dP=PATH(2:end,:)-PATH(1:end-1,:);
    segL=sqrt(sum(dP.^2,2)); Ltot=sum(segL);
    vref=Ltot/Tf; cumL=[0;cumsum(segL)]; uhat=dP./segL;
    ref_xy=@(t) poly_pos(t,PATH,cumL,uhat,vref,Tf);
    ref_d1=@(t) poly_vel(t,PATH,cumL,uhat,vref,Tf);
    Ns=600; ts=linspace(0,Tf,Ns).'; XYref_samp=zeros(Ns,2);
    for k=1:Ns, XYref_samp(k,:)=ref_xy(ts(k)).'; end
end

function xy = poly_pos(t,PATH,cumL,uhat,vref,Tf)
    t=max(0,min(Tf,t)); s=vref*t;
    if s>=cumL(end), xy=PATH(end,:).'; return; end
    i=find(cumL<=s,1,'last');
    if i==numel(cumL), i=i-1; end
    xy=PATH(i,:).'+(s-cumL(i))*uhat(i,:).';
end

function vxy = poly_vel(t,PATH,cumL,uhat,vref,Tf)
    t=max(0,min(Tf,t)); s=vref*t;
    if s>=cumL(end), vxy=[0;0]; return; end
    i=find(cumL<=s,1,'last');
    if i==numel(cumL), i=i-1; end
    vxy=vref*uhat(i,:).';
end

function result = map(value, fromLow, fromHigh, toLow, toHigh)
    result = (value - fromLow) * (toHigh - toLow) / (fromHigh - fromLow) + toLow;
end