function [X_t, Y_t, t_vec] = simulasiGAo(hasil, info, dt)
% SIMULASIGA  Menghitung posisi tiap paket di setiap titik waktu,
% berdasarkan hasil penjadwalan GA (info.tstart, info.vscale, info.Tnom,
% info.finish dari ga_scheduling_avoidance.m). Dipakai terpisah dari
% evaluasi fitness optimizer. Untuk studi final, dt verifikasi dapat
% disamakan dengan dt fitness agar grid waktu konsisten.
%
% INPUT
%   hasil : struct keluaran maincekTabrakanN.m (butuh .n, .Nt, .pathX, .pathY)
%   info  : struct keluaran ga_scheduling_avoidance.m (.tstart, .vscale,
%           .Tnom, .finish, .makespan)
%   dt    : (opsional) langkah waktu simulasi, default 0.01 s
%
% OUTPUT
%   X_t, Y_t : matrix [n x length(t_vec)], posisi tiap paket (NaN jika
%              paket belum/sudah tidak ada di grid pada waktu tsb)
%   t_vec    : vector waktu simulasi, 0:dt:makespan

    if nargin < 3 || isempty(dt); dt = 0.01; end
    if ~(isscalar(dt) && isfinite(dt) && dt > 0)
        error('dt simulasi harus skalar positif dan finite.');
    end

    n  = hasil.n;
    sGrid = linspace(0,1,hasil.Nt);

    t_vec = 0:dt:info.makespan;
    X_t = nan(n, numel(t_vec));
    Y_t = nan(n, numel(t_vec));

    for i = 1:n
        for it = 1:numel(t_vec)
            t = t_vec(it);
            if t < info.tstart(i) || t > info.finish(i)
                continue;   % belum dispatch / sudah keluar grid
            end
            sFrac = min(max((t-info.tstart(i))*info.vscale(i)/info.Tnom(i), 0), 1);
            X_t(i,it) = interp1(sGrid, hasil.pathX{i}, sFrac, 'linear');
            Y_t(i,it) = interp1(sGrid, hasil.pathY{i}, sFrac, 'linear');
        end
    end
end
