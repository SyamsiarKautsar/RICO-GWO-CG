function [path_x_t, path_y_t] = interp_time(path, Tf, Nt)
% Interpolasi path QL ke grid waktu seragam [0, Tf] dengan Nt titik
% sehingga posisi paket pada setiap time step t_k = (k-1)*Tf/(Nt-1)
% konsisten dengan trajectory tracking berbasis FPDTC.
%
% Input:
%   path : [N x 2] array titik-titik cell dari Q-Learning [cell_x, cell_y]
%   Tf   : total waktu transfer [s]  (sama untuk semua paket)
%   Nt   : jumlah titik waktu (misal: Tf/dt + 1, dt = 1e-3)
%
% Output:
%   path_x_t : [1 x Nt] posisi x paket pada setiap time step
%   path_y_t : [1 x Nt] posisi y paket pada setiap time step

    % Konversi dari koordinat cell ke meter (offset 0.5 seperti interp.m)
    px = path(:,1) - 0.5;
    py = path(:,2) - 0.5;

    % Hitung panjang kumulatif path (arc length)
    diffs  = diff([px, py]);
    seg_len = sqrt(sum(diffs.^2, 2));   % panjang tiap segmen
    cum_len = [0; cumsum(seg_len)];      % panjang kumulatif
    L_total = cum_len(end);              % total panjang path

    % Parameter s ∈ [0,1]: posisi sepanjang path (arc-length normalized)
    % Pada trajectory tracking: s(t) = v_ref * t / L_total = t / Tf
    % sehingga s_k = (k-1)/(Nt-1) untuk k = 1..Nt
    s_query = linspace(0, 1, Nt);        % [1 x Nt]
    s_nodes = cum_len / L_total;         % [N x 1] parameter s di setiap node

    % Interpolasi posisi x dan y pada s_query
    path_x_t = interp1(s_nodes, px, s_query, 'linear');
    path_y_t = interp1(s_nodes, py, s_query, 'linear');
end