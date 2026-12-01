function D = deviasiResampling(hasil, nDense, rawOffset)
% DEVIASIRESAMPLING  Deviation between the resampled reference path
% (hasil.pathX/pathY, Nt points, used by the optimizer, conflict graph and
% verification) and the raw Q-learning polyline (hasil.paths) -- Reviewer 1,
% point 1B.
%
% Two measures per package (lengths in CELL units, 1 cell = 20 cm):
%   hausdorff : geometric Hausdorff distance between both polylines
%               (corner cutting of the linear interpolation).
%   syncEuc / syncInf : max time-synchronous deviation
%               | p_raw(s) - p_res(s) |  over s in [0,1], where p_raw is the
%               raw polyline parameterised by its own arc-length fraction and
%               p_res is the resampled path at the same fraction s (exactly how
%               the optimizer maps s). syncInf (Chebyshev norm) is the term
%               that enters the axis-separation safety budget:
%               g_actual >= g_ref - (delta_i + delta_j) - (eps_i + eps_j).
%   lenRatio  : length(resampled polyline) / L_i (L from raw path).
%   segCV     : coefficient of variation of the resampled segment lengths
%               (0 = perfectly uniform in arc length).
%
% The FSTC scripts (make_polyline_ref) track the RAW polyline through the
% cell centres with the same timing law (speed 40*vscale cm/s, delay
% tstart), so syncInf is exactly the reference mismatch the closed loop sees.

    if nargin < 2 || isempty(nDense); nDense = 4000; end
    % interp_time.m maps raw cell indices to cell-centre coordinates with
    % px = path - 0.5, so the raw polyline must be shifted the same way.
    if nargin < 3 || isempty(rawOffset); rawOffset = 0.5; end
    n = hasil.n;
    sGrid = linspace(0,1,hasil.Nt)';
    s = linspace(0,1,nDense)';

    Package = (1:n)';
    hausdorff = zeros(n,1); syncEuc = zeros(n,1); syncInf = zeros(n,1);
    lenRatio = zeros(n,1); segCV = zeros(n,1); sAtMax = zeros(n,1);

    for i = 1:n
        P = hasil.paths{i} - rawOffset;                    % same frame as pathX
        P = P([true; any(diff(P,1,1) ~= 0, 2)], :);       % drop duplicates
        Q = [hasil.pathX{i}(:) hasil.pathY{i}(:)];

        % ---- geometric Hausdorff (dense sampling of both polylines) ----
        Pd = arcInterp(P, s);
        Qd = [interp1(sGrid, Q(:,1), s), interp1(sGrid, Q(:,2), s)];
        dQP = max(distToPolyline(Qd, P));
        dPQ = max(distToPolyline([P; Pd], Q));
        hausdorff(i) = max(dQP, dPQ);

        % ---- time-synchronous deviation at equal fraction s ----
        E = Pd - Qd;
        [syncEuc(i), k] = max(sqrt(sum(E.^2,2)));
        syncInf(i) = max(max(abs(E),[],2));
        sAtMax(i) = s(k);

        segQ = sqrt(sum(diff(Q,1,1).^2,2));
        lenRatio(i) = sum(segQ)/hasil.L(i);
        segCV(i) = std(segQ)/mean(segQ);
    end

    D.Package = Package;
    D.hausdorff_cm = 20*hausdorff;
    D.syncEuc_cm = 20*syncEuc;
    D.syncInf_cm = 20*syncInf;
    D.sAtMax = sAtMax;
    D.lenRatio = lenRatio;
    D.segCV = segCV;
    D.deltaInf_cell = syncInf;    % per-package delta for the safety budget
end


function Pq = arcInterp(P, s)
% Point at arc-length fraction s along polyline P.
    seg = sqrt(sum(diff(P,1,1).^2,2));
    cum = [0; cumsum(seg)];
    if cum(end) == 0
        Pq = repmat(P(1,:), numel(s), 1);
        return;
    end
    u = cum/cum(end);
    Pq = [interp1(u, P(:,1), s, 'linear'), interp1(u, P(:,2), s, 'linear')];
end


function d = distToPolyline(Pts, V)
% Distance from every row of Pts to the polyline with vertices V.
    A = V(1:end-1,:); B = V(2:end,:);
    AB = B - A;
    L2 = sum(AB.^2,2); L2(L2 == 0) = eps;
    d = inf(size(Pts,1),1);
    for k = 1:size(A,1)
        AP = Pts - A(k,:);
        tt = min(max((AP*AB(k,:)')/L2(k), 0), 1);
        C = A(k,:) + tt*AB(k,:);
        d = min(d, sqrt(sum((Pts - C).^2,2)));
    end
end
