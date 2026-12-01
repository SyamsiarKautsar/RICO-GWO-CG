%% HITUNG_NFE  Jumlah evaluasi fitness aktual per metode (Reviewer 1, poin 3)
% Membaca Validation_Results_rev.mat tiap skenario (hasil validasi_statistik_rev),
% menjalankan ulang ABC dengan penghitung (abc_scheduling_avoidanceV4o3_nfe)
% untuk 50 run dengan seed dan parameter yang sama, lalu menghitung NFE
% metode lain secara analitik dari kode V4o3:
%   GA      : N + N*T + [delayShift>0]   (seluruh populasi dievaluasi ulang tiap generasi)
%   PSO     : N + N*T + 1                (evaluasi final selalu dilakukan)
%   GWO/CG  : N + N*T + 1
%   Cuckoo  : N + 2N*T + [delayShift>0]
%   ABC     : N + 2N*T + nScout + [delayShift>0]   (diukur langsung)
% Penghitung tidak memakai bilangan acak, jadi jadwal ABC harus identik dengan
% jadwal tersimpan; ini dicek per run.
%
% Perlu di path: abc_scheduling_avoidanceV4o3_nfe.m (dan file yang dipakai
% validasi_statistik_rev). Waktu: ~2 s per run ABC -> < 10 menit total.

clear; clc;

%% ===== SETTINGS =====
% Isi path ke Validation_Results_rev.mat untuk Skenario I-IV.
% Biarkan '' untuk memilih lewat dialog.
RES_FILE = {'', '', '', ''};
Npop = 5; Tmax = 150;            % sama dengan validasi_statistik_rev
OUT_DIR = ['NFE_' char(datetime('now','Format','yyyyMMdd_HHmmss'))];
if ~exist(OUT_DIR,'dir'); mkdir(OUT_DIR); end

methods = {'GA','PSO','Cuckoo','ABC','GWO','GWO-CG'};
rows = {};
summ = {};

for s = 1:4
    f = RES_FILE{s};
    if isempty(f)
        [fn, pth] = uigetfile('*.mat', sprintf('Validation_Results_rev.mat Skenario %d', s));
        if isequal(fn,0); error('Dibatalkan.'); end
        f = fullfile(pth, fn);
    end
    S = load(f);
    hasil = S.hasil; infoAll = S.infoAll; keys = S.methodKeys; nRuns = S.nRuns;
    sf = S.safetyFactor;
    fdt = 0.01;  if isfield(S,'fitnessDt');   fdt = S.fitnessDt;   end
    tcap = Inf;  if isfield(S,'fitnessTCap'); tcap = S.fitnessTCap; end
    if isfield(S,'Npop'); Npop = S.Npop; end
    if isfield(S,'Tmax'); Tmax = S.Tmax; end
    scen = sprintf('S%d', s); if isfield(S,'scen'); scen = char(S.scen); end
    ix = @(k) find(strcmp(keys,k),1);
    fprintf('\n=== %s | n = %d | N = %d | T = %d ===\n', scen, hasil.n, Npop, Tmax);

    nfe = nan(nRuns, numel(methods)); nScout = nan(nRuns,1); same = false(nRuns,1);
    for r = 1:nRuns
        shGA = infoAll{r,ix('GA')}.delayShift     > 0;
        shCS = infoAll{r,ix('Cuckoo')}.delayShift > 0;
        nfe(r,1) = Npop + Npop*Tmax + shGA;
        nfe(r,2) = Npop + Npop*Tmax + 1;
        nfe(r,3) = Npop + 2*Npop*Tmax + shCS;
        nfe(r,5) = Npop + Npop*Tmax + 1;
        nfe(r,6) = Npop + Npop*Tmax + 1;

        [~,~,~,iA] = abc_scheduling_avoidanceV4o3_nfe(hasil, ...
            'swarmSize',Npop,'maxIter',Tmax,'seed',r,'safetyFactor',sf, ...
            'dt',fdt,'tCap',tcap,'verbose',false);
        nfe(r,4) = iA.nEval; nScout(r) = iA.nScout;
        ref = infoAll{r,ix('ABC')};
        same(r) = isequal([iA.tstart(:); iA.vscale(:)], [ref.tstart(:); ref.vscale(:)]);
        rows(end+1,:) = {scen, r, nfe(r,1), nfe(r,2), nfe(r,3), nfe(r,4), nScout(r), ...
                         nfe(r,5), nfe(r,6), same(r)}; %#ok<SAGROW>
    end
    if ~all(same)
        warning(['%s: jadwal ABC berbeda dari hasil tersimpan pada %d run. Periksa seed ', ...
                 'atau parameter (mis. versi ABC yang dipakai saat validasi).'], scen, sum(~same));
    end
    fprintf('ABC limit = %d | scout per run: mean %.2f, min %d, max %d | jadwal identik: %d/%d\n', ...
        iA.limit, mean(nScout), min(nScout), max(nScout), sum(same), nRuns);
    for m = 1:numel(methods)
        fprintf('  %-7s NFE mean %8.1f  min %5d  max %5d  (x%.2f of GWO)\n', methods{m}, ...
            mean(nfe(:,m)), min(nfe(:,m)), max(nfe(:,m)), mean(nfe(:,m))/mean(nfe(:,5)));
        summ(end+1,:) = {scen, methods{m}, mean(nfe(:,m)), min(nfe(:,m)), max(nfe(:,m))}; %#ok<SAGROW>
    end
end

T1 = cell2table(rows, 'VariableNames', {'Scenario','Run','GA','PSO','Cuckoo','ABC', ...
    'ABC_nScout','GWO','GWO_CG','ABC_SameSchedule'});
T2 = cell2table(summ, 'VariableNames', {'Scenario','Method','NFE_mean','NFE_min','NFE_max'});
writetable(T1, fullfile(OUT_DIR,'NFE_per_run.csv'));
writetable(T2, fullfile(OUT_DIR,'NFE_summary.csv'));
fprintf('\nTersimpan di %s (NFE_per_run.csv, NFE_summary.csv)\n', OUT_DIR);
