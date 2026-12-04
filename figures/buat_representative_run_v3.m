%% BUAT_REPRESENTATIVE_RUN
%  Membuat ulang angka dan gambar "representative run" Section 3.2.1-3.2.4
%  (Fig. 11, 14, 17, 20) dari hasil simulasiFSTC_multi (holdBeforeStart = true),
%  menggantikan skrip FSTC lama (modul_rev_4w_*) yang membuat paket merayap
%  sekitar 3,5 cm sebelum tstart.
%
%  Sumber per skenario (hasil analisis_keselamatan_poin1, bagian F):
%    <folder>\Validation_Results_rev.mat          -> hasil, infoAll, makespanMatrix
%    <folder>\Poin1\FSTC_RepresentativeRun.mat    -> Frep, infoRep, repRun
%  Bila FSTC_RepresentativeRun.mat tidak ada, run median dicari dan disimulasikan
%  ulang dengan simulasiFSTC_multi (set FSTC_OPTS sama seperti fstcOpts di
%  analisis_keselamatan_poin1).
%
%  Output (folder figs_representative_<yyyyMMdd_HHmmss>):
%    fig11a..d_s1_snapshot.png, fig14a..d_s2_..., fig17a..d_s3_..., fig20a..d_s4_...
%    (tanpa judul waktu; waktu snapshot ditulis di caption naskah)
%    representative_runs_summary.txt  (jadwal, RMSE, galat maks, kalimat siap salin)
%
%  Waktu snapshot = SNAP_T di bawah; nilai inilah yang dikutip di keterangan
%  gambar naskah revisi (Gambar 11, 14, 17, 20) dan Supplementary (Gbr. S1-S4).
%  Jika jadwal run representatif berubah, periksa ulang (lihat SNAP_AUTO).

clear; clc; close all;

%% ==================== SETTINGS ====================
% Path Validation_Results_rev.mat per skenario ('' = pilih lewat dialog)
RES_FILE = { ...
    '', ...   % Scenario I   (ValidasiRev_..._scenI_...\Validation_Results_rev.mat)
    '', ...   % Scenario II
    '', ...   % Scenario III
    ''};      % Scenario IV  (ValidasiRev_Npop5_Tmax150_K5_scenIV_20261108_120350\...)

SCEN_RUN  = [1 2 3 4];        % skenario yang diproses
METHOD    = 'GWO-CG';
OUT_DIR   = ['figs_representative_' char(datetime('now','Format','yyyyMMdd_HHmmss'))];   % folder output + timestamp
FSTC_OPTS = {};               % opsi simulasiFSTC_multi bila perlu simulasi ulang

% Waktu snapshot [s]. Naskah utama memakai 3 dari 4: Gbr. 11 = (b,c,d),
% Gbr. 14 = (a,b,c), Gbr. 17 = (a,b,c), Gbr. 20 = (b,c,d). Supplementary
% Gbr. S1-S4 memakai keempatnya.
SNAP_T = { [1.450 2.960 4.170  7.180], ...   % Fig. 11 / S1, Scenario I
           [1.130 3.680 5.740  6.570], ...   % Fig. 14 / S2, Scenario II
           [2.130 4.520 7.350  9.845], ...   % Fig. 17 / S3, Scenario III
           [1.840 4.270 9.080 10.770] };     % Fig. 20 / S4, Scenario IV
SNAP_AUTO = false;   % true: abaikan SNAP_T, pakai 15/35/65/95% dari makespan baru

FIG_NAME  = {'fig11','fig14','fig17','fig20'};
SCEN_NAME = {'I','II','III','IV'};
GRID      = {[13 14], [13 14], [14 15], [15 16]};   % [kolom baris], Table 7

% tstart run representatif di naskah awal (hanya untuk pembanding)
TSTART_OLD = { [1.213 3.511 0 1.419], ...
               [1.885 2.799 3.429 0 1.935 0.249], ...
               [1.685 1.187 1.699 0 4.158 4.764 4.526 4.840], ...
               [3.581 1.632 5.065 1.622 4.217 0.528 0 3.928 3.850 3.491] };

CELL_CM = 20;
dimsCm = @(code) [22 22] + (code == 3)*[20 0];          % ukuran S [22 22], M [42 22] cm
CLR = [0.85 0.10 0.10; 0.00 0.30 0.85; 0.00 0.55 0.15; 0.95 0.55 0.00; 0.75 0.00 0.75;
       0.00 0.65 0.75; 0.45 0.20 0.60; 0.70 0.60 0.00; 0.10 0.10 0.10; 0.55 0.30 0.10];
FS = 15;            % font sumbu, bold (gambar dipasang 0.232\textwidth di naskah)
DPI = 600;          % resolusi PNG

if ~exist(OUT_DIR,'dir'); mkdir(OUT_DIR); end
fid = fopen(fullfile(OUT_DIR,'representative_runs_summary.txt'),'w');
cleanupObj = onCleanup(@() fclose(fid));
logf = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];

%% ==================== LOOP SKENARIO ====================
for s = SCEN_RUN
    % ---------- load ----------
    rf = RES_FILE{s};
    if isempty(rf)
        [f, pth] = uigetfile('*.mat', sprintf('Validation_Results_rev.mat Scenario %s', SCEN_NAME{s}));
        if isequal(f,0); error('File Scenario %s tidak dipilih.', SCEN_NAME{s}); end
        rf = fullfile(pth, f);
    end
    S = load(rf);
    hasil = S.hasil;  n = hasil.n;
    iM = find(strcmp(S.methodKeys, METHOD), 1);
    repFile = fullfile(fileparts(rf), 'Poin1', 'FSTC_RepresentativeRun.mat');
    if exist(repFile, 'file')
        R = load(repFile);  F = R.Frep;  info = R.infoRep;  repRun = R.repRun;
        src = repFile;
    else
        msp = S.makespanMatrix(:, iM);
        [~, repRun] = min(abs(msp - median(msp)));
        info = S.infoAll{repRun, iM};
        F = simulasiFSTC_multi(hasil, info, FSTC_OPTS{:});
        src = 'simulasiFSTC_multi (simulasi ulang)';
    end

    % ---------- konversi posisi ke cm (deteksi konvensi otomatis) ----------
    X = F.X; Y = F.Y; t = F.t(:).';
    st = cell2mat(cellfun(@(P) P(1,:), hasil.paths(:), 'UniformOutput', false));   % n x 2, indeks sel
    cand = {@(a) CELL_CM*a, @(a) CELL_CM*a - CELL_CM/2};   % pusat sel: 20*X  atau  20*X-10
    err0 = zeros(1,2);
    for c = 1:2
        err0(c) = max(hypot(cand{c}(X(:,1)) - (CELL_CM*st(:,1)-CELL_CM/2), ...
                            cand{c}(Y(:,1)) - (CELL_CM*st(:,2)-CELL_CM/2)));
    end
    [eBest, cBest] = min(err0);
    if eBest > 1, warning('Scen %s: posisi awal beda %.2f cm dari sel inbound, cek satuan F.X/F.Y.', SCEN_NAME{s}, eBest); end
    toCm = cand{cBest};
    Xc = toCm(X); Yc = toCm(Y);

    % ---------- status per waktu ----------
    tst = info.tstart(:).';  vsc = info.vscale(:).';
    fin = info.finish(:).';
    if isfield(F,'presArr')
        started = t >= tst(:);                    % n x T
        arrivedM = started & ~F.presArr;          % sudah tiba (tidak lagi hadir setelah start)
    else
        goal = cell2mat(cellfun(@(P) P(end,:), hasil.paths(:), 'UniformOutput', false));
        d = hypot(Xc - (CELL_CM*goal(:,1)-CELL_CM/2), Yc - (CELL_CM*goal(:,2)-CELL_CM/2));
        arrivedM = logical(cummax(double(d <= 2), 2));
    end
    tArr = nan(1,n);
    for i = 1:n
        k = find(arrivedM(i,:), 1);
        if ~isempty(k), tArr(i) = t(k); end
    end

    % ---------- ringkasan teks ----------
    logf('\n==================== Scenario %s ====================\n', SCEN_NAME{s});
    logf('Sumber: %s | run %d (makespan paling dekat median) | makespan = %.3f s\n', src, repRun, info.makespan);
    logf('%-5s %-4s %8s %8s %9s %9s %9s %9s\n','Pkt','Tipe','tstart','vscale','finish','tiba','RMSE[m]','emax[cm]');
    for i = 1:n
        tp = 'S'; if hasil.sizes(i) == 3, tp = 'M'; end
        logf('P%-4d %-4s %8.3f %8.3f %9.3f %9.3f %9.4f %9.2f\n', i, tp, tst(i), vsc(i), fin(i), tArr(i), ...
            F.rmse_cm(i)/100, F.maxErr_cm(i));
    end
    [~, ord] = sort(tst);
    logf('Urutan berangkat: %s\n', strjoin(arrayfun(@(k) sprintf('P%d', k), ord, 'UniformOutput', false), ', '));
    [~, last] = max(fin);
    logf('Paket terakhir (referensi): P%d pada %.3f s\n', last, fin(last));
    logf('-- kalimat siap salin --\n');
    logf('the departure delays of P1--P%d are %s~s, and the speed-scaling factors are %s.\n', n, ...
        listStr(tst, '%.3f'), listStr(vsc, '%.3f'));
    logf('The tracking RMSEs of P1--P%d are %s~m.\n', n, listStr(F.rmse_cm/100, '%.4f'));
    old = TSTART_OLD{s};
    if numel(old) == n && max(abs(old - tst)) < 2e-3
        logf('Jadwal SAMA dengan naskah awal -> cukup ganti angka RMSE dan gambar.\n');
    else
        logf('PERHATIAN: jadwal BERBEDA dari naskah awal (max |dtstart| = %.3f s) -> teks paragraf skenario ini perlu ditulis ulang.\n', ...
            max(abs(old - tst)));
    end

    % ---------- waktu snapshot ----------
    if SNAP_AUTO
        ts = round([0.15 0.35 0.65 0.95]*info.makespan, 3);
    else
        ts = SNAP_T{s};
    end
    if any(ts > t(end)), warning('Scen %s: snapshot setelah akhir simulasi dipotong.', SCEN_NAME{s}); ts = min(ts, t(end)); end
    logf('Snapshot: %s s\n', strjoin(arrayfun(@(v) sprintf('%.3f', v), ts, 'UniformOutput', false), ', '));

    % ---------- gambar snapshot ----------
    G = GRID{s};  xmax = G(1)*CELL_CM;  ymax = G(2)*CELL_CM;
    sub = 'abcd';
    for q = 1:numel(ts)
        [~, k] = min(abs(t - ts(q)));
        fig = figure('Color','w','Units','centimeters','Position',[2 2 12 12.5],'Visible','off');
        ax = axes(fig); hold(ax,'on'); axis(ax,'equal');
        % grid modul
        for ci = 0:G(1)-1
            for cj = 0:G(2)-1
                rectangle(ax,'Position',[ci*CELL_CM cj*CELL_CM CELL_CM CELL_CM],'EdgeColor',[0.78 0.78 0.78],'LineWidth',0.4);
            end
        end
        % jalur referensi QL dan titik tujuan
        for i = 1:n
            P = CELL_CM*hasil.paths{i} - CELL_CM/2;
            plot(ax, P(:,1), P(:,2), 'k--', 'LineWidth', 0.8);
        end
        for i = 1:n
            P = CELL_CM*hasil.paths{i} - CELL_CM/2;
            plot(ax, P(end,1), P(end,2), 'o', 'MarkerSize', 7, 'MarkerFaceColor', CLR(i,:), 'MarkerEdgeColor', CLR(i,:));
        end
        % jejak & paket
        for i = 1:n
            on = (t <= t(k)) & (t >= tst(i));
            if any(on), plot(ax, Xc(i,on), Yc(i,on), '-', 'Color', CLR(i,:), 'LineWidth', 1.8); end
            wh = dimsCm(double(hasil.sizes(i)));
            ls = '-'; if arrivedM(i,k), ls = '--'; end
            rectangle(ax,'Position',[Xc(i,k)-wh(1)/2, Yc(i,k)-wh(2)/2, wh(1), wh(2)], ...
                'EdgeColor', CLR(i,:), 'LineWidth', 2.0, 'LineStyle', ls);
            text(ax, Xc(i,k), Yc(i,k), sprintf('%d', i), 'FontSize', FS-2, 'FontWeight', 'bold', ...
                'HorizontalAlignment','center','VerticalAlignment','middle','Color',[0.15 0.15 0.15]);
        end
        xlim(ax,[-15 xmax+15]); ylim(ax,[-15 ymax+15]);   % margin agar kotak di tepi grid tidak terpotong
        xticks(ax, 0:100:xmax); yticks(ax, 0:100:ymax);
        set(ax,'FontSize',FS,'FontWeight','bold','Box','on','Layer','top','LineWidth',1.0);
        ax.YAxis.TickLabelRotation = 90;   % angka sumbu y diputar 90 derajat (hemat ruang horizontal)
        xlabel(ax,'x (cm)','FontSize',FS,'FontWeight','bold');
        ylabel(ax,'y (cm)','FontSize',FS,'FontWeight','bold');
        % waktu snapshot tidak ditulis di gambar (cukup di caption naskah)
        fn = fullfile(OUT_DIR, sprintf('%s%s_s%d_snapshot.png', FIG_NAME{s}, sub(q), s));
        exportgraphics(fig, fn, 'Resolution', DPI);
        close(fig);
    end
    logf('Gambar disimpan: %s/%sa-d_s%d_snapshot.png\n', OUT_DIR, FIG_NAME{s}, s);
end
logf('\nSelesai. Catatan: definisi RMSE = F.rmse_cm dari simulasiFSTC_multi (sama dengan Tabel 15).\n');

%% ==================== HELPER ====================
function s = listStr(v, fmt)
    c = arrayfun(@(a) sprintf(fmt, a), v(:).', 'UniformOutput', false);
    c = regexprep(c, '^0\.000$', '0');
    if numel(c) == 1, s = c{1}; return; end
    if numel(c) == 2, s = [c{1} ' and ' c{2}]; return; end
    s = [strjoin(c(1:end-1), ', ') ', and ' c{end}];
end
