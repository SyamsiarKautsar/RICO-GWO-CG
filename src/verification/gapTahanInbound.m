function R = gapTahanInbound(hasil, info, safetyFactor)
% GAPTAHANINBOUND  Exact continuous-time clearance between a package that is
% still HELD at its inbound cell and the packages that are already moving
% (departure-side counterpart of the arrival-window check).
%
% cekKontinuEksak only checks a pair while BOTH packages are on the conveyor
% (tstart <= t <= finish). The scheduler excludes a package before tstart,
% because it is assumed to be held on the infeed conveyor. In the closed-loop
% simulation and in the delivery figures, however, that package is drawn at
% rest at the first cell of its path. This function quantifies how close a
% moving package ever gets to such a held package, so that the exemption can
% be stated as a measured result instead of an assumption.
%
% Model: package i is at rest at (pathX{i}(1), pathY{i}(1)) for 0 <= t <= tstart_i.
% Package j follows the SAME reference motion model as cekKontinuEksak, i.e.
% piecewise linear in t with break points tstart_j + sGrid_k*Tnom_j/vscale_j.
% On every sub-interval the gap is again the maximum of four affine functions
% of t, so its minimum is exact (no time sampling).
%
% The gap definition, the footprint offsets and the "g <= 0 means overlap or
% touch" convention are identical to cekKontinuEksak and gapSampel.
%
% INPUT
%   hasil        : struct from maincekTabrakanN3o (.n,.Nt,.sizes,.pathX,.pathY)
%   info         : schedule (.tstart,.vscale,.Tnom)
%   safetyFactor : gamma used by the optimizer (default 0)
%
% OUTPUT R (lengths in CELL units; 1 cell = 20 cm)
%   .gapPhys    n x n  DIRECTED: entry (i,j) = exact minimum gap while i is
%                      held at its inbound cell and j is moving
%                      (NaN = no such time interval)
%   .gapMargin  n x n  same, margin-enlarged footprints
%   .tMin       n x n  time at which the physical minimum occurs
%   .minGapPhys, .minGapMargin  scalar minima over all held/moving pairs
%   .critPair   [i j]  pair achieving minGapPhys ([] if none)
%   .physOK, .marginOK          logical verdicts
%   .nHeld                      number of packages with tstart > 0
%   .gapHeldPhys, .gapHeldMargin  n x n symmetric, constant gap between two
%                      packages that are both still held at their inbound
%                      cells (schedule independent, upper triangle filled)

    if nargin < 3 || isempty(safetyFactor); safetyFactor = 0; end

    n = hasil.n;
    sGrid = linspace(0,1,hasil.Nt);
    sGrid = sGrid(:);

    dimsP = zeros(n,4);
    dimsM = zeros(n,4);
    for i = 1:n
        [dimsP(i,1),dimsP(i,2),dimsP(i,3),dimsP(i,4)] = ...
            pkgMarginDimsLocal(hasil.sizes(i), 0);
        [dimsM(i,1),dimsM(i,2),dimsM(i,3),dimsM(i,4)] = ...
            pkgMarginDimsLocal(hasil.sizes(i), safetyFactor);
    end

    tstart = info.tstart(:);
    vscale = info.vscale(:);
    Tnom   = info.Tnom(:);
    finish = tstart + Tnom./vscale;   % same expression as cekKontinuEksak

    nodeT = cell(1,n);
    xh = zeros(n,1); yh = zeros(n,1);
    for i = 1:n
        nodeT{i} = tstart(i) + sGrid*Tnom(i)/vscale(i);
        nodeT{i}(end) = finish(i);
        xh(i) = hasil.pathX{i}(1);    % inbound cell, where the package waits
        yh(i) = hasil.pathY{i}(1);
    end

    gapP = nan(n,n);
    gapM = nan(n,n);
    tMin = nan(n,n);

    for i = 1:n                       % i is HELD on the infeed
        if tstart(i) <= 0; continue; end
        for j = 1:n                   % j is MOVING on the conveyor
            if j == i; continue; end
            tA = tstart(j);
            tB = min(tstart(i), finish(j));
            if tA > tB
                continue;             % j never moves while i is still held
            end

            tj = nodeT{j};
            tb = unique([tA; tB; tj(tj > tA & tj < tB)]);

            [xj,yj] = posAt(tj, hasil.pathX{j}, hasil.pathY{j}, tb);
            xi = repmat(xh(i), numel(tb), 1);
            yi = repmat(yh(i), numel(tb), 1);

            [gP, tP] = minGapPiecewise(xi,yi,xj,yj,tb,dimsP(i,:),dimsP(j,:));
            gM       = minGapPiecewise(xi,yi,xj,yj,tb,dimsM(i,:),dimsM(j,:));

            gapP(i,j) = gP;
            gapM(i,j) = gM;
            tMin(i,j) = tP;
        end
    end

    % --- both packages still held: constant gap, independent of the schedule
    gH = nan(n,n); gHM = nan(n,n);
    for i = 1:n-1
        for j = i+1:n
            gH(i,j)  = staticGap(xh(i),yh(i),xh(j),yh(j),dimsP(i,:),dimsP(j,:));
            gHM(i,j) = staticGap(xh(i),yh(i),xh(j),yh(j),dimsM(i,:),dimsM(j,:));
        end
    end

    [mp, lin] = minOrNaN(gapP(:));
    R.gapPhys      = gapP;
    R.gapMargin    = gapM;
    R.tMin         = tMin;
    R.minGapPhys   = mp;
    R.minGapMargin = minOrNaN(gapM(:));
    if isnan(mp)
        R.critPair = [];
    else
        [ci,cj] = ind2sub([n n], lin);
        R.critPair = [ci cj];
    end
    R.physOK       = ~any(gapP(:) <= 0);
    R.marginOK     = ~any(gapM(:) <= 0);
    R.nHeld        = sum(tstart > 0);
    R.gapHeldPhys   = gH;
    R.gapHeldMargin = gHM;
    R.safetyFactor  = safetyFactor;
end


function [x,y] = posAt(tNode, px, py, tq)
% Exact copy of the helper in cekKontinuEksak.
    tq = min(max(tq, tNode(1)), tNode(end));
    x = interp1(tNode, px(:), tq, 'linear');
    y = interp1(tNode, py(:), tq, 'linear');
end


function g = staticGap(xi,yi,xj,yj,di,dj)
% Same gap definition as gapSampel/pairGap, for two fixed positions.
    ai = -di(3); bi = -di(3)+di(1); aj = -dj(3); bj = -dj(3)+dj(1);
    ci = -di(4); ei = -di(4)+di(2); cj = -dj(4); ej = -dj(4)+dj(2);
    gx = max((xj+aj) - (xi+bi), (xi+ai) - (xj+bj));
    gy = max((yj+cj) - (yi+ei), (yi+ci) - (yj+ej));
    g  = max(gx, gy);
end


function [gmin, tmin] = minGapPiecewise(xi,yi,xj,yj,tb,di,dj)
% Exact copy of the helper in cekKontinuEksak (works unchanged when one of
% the two packages is stationary, because g is still the maximum of four
% affine functions of t on each sub-interval).
    ai = -di(3); bi = -di(3) + di(1);
    aj = -dj(3); bj = -dj(3) + dj(1);
    ci = -di(4); ei = -di(4) + di(2);
    cj = -dj(4); ej = -dj(4) + dj(2);

    dx = xi(:) - xj(:);
    dy = yi(:) - yj(:);

    if numel(tb) == 1
        gmin = max([-dx+aj-bi, dx+ai-bj, -dy+cj-ei, dy+ci-ej]);
        tmin = tb;
        return;
    end

    dx0 = dx(1:end-1); ddx = dx(2:end) - dx0;
    dy0 = dy(1:end-1); ddy = dy(2:end) - dy0;

    A = [-dx0+aj-bi,  dx0+ai-bj, -dy0+cj-ei,  dy0+ci-ej];
    B = [-ddx,        ddx,       -ddy,        ddy      ];
    M = size(A,1);

    lp = [1 2; 1 3; 1 4; 2 3; 2 4; 3 4];
    tauC = zeros(M, 2 + size(lp,1));
    tauC(:,2) = 1;
    for q = 1:size(lp,1)
        den = B(:,lp(q,1)) - B(:,lp(q,2));
        tau = (A(:,lp(q,2)) - A(:,lp(q,1))) ./ den;
        tau(~isfinite(tau) | tau < 0 | tau > 1) = 0;
        tauC(:,2+q) = tau;
    end

    gC = zeros(M, size(tauC,2));
    for c = 1:size(tauC,2)
        gC(:,c) = max(A + B.*tauC(:,c), [], 2);
    end

    [gRow, idxC] = min(gC, [], 2);
    [gmin, m] = min(gRow);
    tmin = tb(m) + tauC(m, idxC(m))*(tb(m+1) - tb(m));
end


function [v, idx] = minOrNaN(x)
    idx = NaN;
    ok = isfinite(x);
    if ~any(ok); v = NaN; return; end
    xf = x; xf(~ok) = inf;
    [v, idx] = min(xf);
end


function [w,h,ovrw,ovrh] = pkgMarginDimsLocal(sizeCode, safetyFactor)
% Exact copy of pkgMarginDims in the V4o2 optimizers / cekKontinuEksak.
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
