function [X, Y] = posisiReferensi(hasil, info, t)
% POSISIREFERENSI  Vectorized reference positions at ARBITRARY times t.
% Same motion model as simulasiGAo.m (which only works on 0:dt:makespan),
% so it can be evaluated on the time vector of an FSTC simulation to
% compute tracking errors e(t) = p_actual(t) - p_ref(t).
%
% OUTPUT X, Y : n x numel(t) in CELL units, NaN when the package is absent.

    n = hasil.n;
    sGrid = linspace(0,1,hasil.Nt);
    t = t(:)';
    X = nan(n, numel(t));
    Y = nan(n, numel(t));
    finish = info.tstart(:) + info.Tnom(:)./info.vscale(:);

    for i = 1:n
        mask = (t >= info.tstart(i)) & (t <= finish(i));
        if ~any(mask); continue; end
        s = (t(mask) - info.tstart(i))*info.vscale(i)/info.Tnom(i);
        s = min(max(s,0),1);
        X(i,mask) = interp1(sGrid, hasil.pathX{i}, s, 'linear');
        Y(i,mask) = interp1(sGrid, hasil.pathY{i}, s, 'linear');
    end
end
