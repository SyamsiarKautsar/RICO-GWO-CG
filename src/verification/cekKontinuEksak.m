function R = cekKontinuEksak(hasil, info, safetyFactor)
% CEKKONTINUEKSAK  Exact continuous-time collision / safety-margin check of
% one schedule on the REFERENCE motion model (Reviewer 1, point 1A).
%
% Reference model (identical to simulasiGAo.m and to the optimizer fitness):
%   p_i(t) = interp1(sGrid, path_i, (t - tstart_i)*vscale_i/Tnom_i),
%   package i is present for tstart_i <= t <= finish_i.
% The map t -> s is linear, so p_i(t) is piecewise LINEAR in time, with
% break points at the node times  T_ik = tstart_i + sGrid_k*Tnom_i/vscale_i.
%
% For a pair (i,j) the axis-separation gap is
%   gx(t) = max( (x_j+a_j) - (x_i+b_i), (x_i+a_i) - (x_j+b_j) )
%   gy(t) = (same for y)
%   g(t)  = max( gx(t), gy(t) )
% where [x+a, x+b] is the x-extent of a footprint (a = -ovrw, b = -ovrw+w,
% exactly as in pkgMarginDims). On every sub-interval between merged break
% points, g is the maximum of FOUR linear functions of time, i.e. convex and
% piecewise linear, so its minimum lies at an end point or at an
% intersection of two of those lines. All candidates are evaluated, hence
% min_t g(t) is EXACT (no time sampling at all).
%
%   g <= 0  <=> footprints overlap or touch (same ">= 0" convention as the
%               fitness and verifikasiTabrakanMarginV2o).
%   g  > 0  is a lower bound of the Euclidean clearance between the boxes.
%
% INPUT
%   hasil        : struct from maincekTabrakanN3o (.n,.Nt,.sizes,.pathX,.pathY)
%   info         : schedule (.tstart,.vscale,.Tnom,.finish)
%   safetyFactor : gamma used by the optimizer (default 0)
%
% OUTPUT R (lengths in CELL units; 1 cell = 20 cm)
%   .gapPhys    n x n  exact minimum gap, physical footprint (NaN = never
%                      present at the same time)
%   .gapMargin  n x n  exact minimum gap, margin-enlarged footprint
%   .tMinPhys   n x n  time at which the physical minimum occurs
%   .physPairs  k x 2  pairs with gapPhys   <= 0
%   .marginPairs k x 2 pairs with gapMargin <= 0
%   .minGapPhys, .minGapMargin  scalar minima over all co-present pairs
%   .physOK, .marginOK          logical verdicts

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
    finish = tstart + Tnom./vscale;   % same expression as optimizer/simulasiGAo

    nodeT = cell(1,n);
    for i = 1:n
        nodeT{i} = tstart(i) + sGrid*Tnom(i)/vscale(i);
        nodeT{i}(end) = finish(i);    % guard against round-off at the end
    end

    gapP = nan(n,n);
    gapM = nan(n,n);
    tMin = nan(n,n);

    for i = 1:n-1
        for j = i+1:n
            tA = max(tstart(i), tstart(j));
            tB = min(finish(i), finish(j));
            if tA > tB
                continue;   % never on the conveyor at the same time
            end

            ti = nodeT{i};
            tj = nodeT{j};
            tb = unique([tA; tB; ti(ti > tA & ti < tB); tj(tj > tA & tj < tB)]);

            [xi,yi] = posAt(ti, hasil.pathX{i}, hasil.pathY{i}, tb);
            [xj,yj] = posAt(tj, hasil.pathX{j}, hasil.pathY{j}, tb);

            [gP, tP] = minGapPiecewise(xi,yi,xj,yj,tb,dimsP(i,:),dimsP(j,:));
            gM       = minGapPiecewise(xi,yi,xj,yj,tb,dimsM(i,:),dimsM(j,:));

            gapP(i,j) = gP; gapP(j,i) = gP;
            gapM(i,j) = gM; gapM(j,i) = gM;
            tMin(i,j) = tP; tMin(j,i) = tP;
        end
    end

    U = triu(true(n),1);
    [pi_,pj_] = find(U & gapP <= 0);
    [mi_,mj_] = find(U & gapM <= 0);

    R.gapPhys      = gapP;
    R.gapMargin    = gapM;
    R.tMinPhys     = tMin;
    R.physPairs    = [pi_(:) pj_(:)];
    R.marginPairs  = [mi_(:) mj_(:)];
    R.minGapPhys   = minOrNaN(gapP(U));
    R.minGapMargin = minOrNaN(gapM(U));
    R.physOK       = isempty(pi_);
    R.marginOK     = isempty(mi_);
    R.safetyFactor = safetyFactor;
end


function [x,y] = posAt(tNode, px, py, tq)
    tq = min(max(tq, tNode(1)), tNode(end));
    x = interp1(tNode, px(:), tq, 'linear');
    y = interp1(tNode, py(:), tq, 'linear');
end


function [gmin, tmin] = minGapPiecewise(xi,yi,xj,yj,tb,di,dj)
% Exact minimum of g(t) = max(gx,gy) over the merged break points tb.
    ai = -di(3); bi = -di(3) + di(1);     % x-extent offsets of i
    aj = -dj(3); bj = -dj(3) + dj(1);     % x-extent offsets of j
    ci = -di(4); ei = -di(4) + di(2);     % y-extent offsets of i
    cj = -dj(4); ej = -dj(4) + dj(2);     % y-extent offsets of j

    dx = xi(:) - xj(:);
    dy = yi(:) - yj(:);

    if numel(tb) == 1
        gmin = max([-dx+aj-bi, dx+ai-bj, -dy+cj-ei, dy+ci-ej]);
        tmin = tb;
        return;
    end

    dx0 = dx(1:end-1); ddx = dx(2:end) - dx0;
    dy0 = dy(1:end-1); ddy = dy(2:end) - dy0;

    % four lines  alpha + beta*tau,  tau in [0,1] on every sub-interval
    A = [-dx0+aj-bi,  dx0+ai-bj, -dy0+cj-ei,  dy0+ci-ej];
    B = [-ddx,        ddx,       -ddy,        ddy      ];
    M = size(A,1);

    lp = [1 2; 1 3; 1 4; 2 3; 2 4; 3 4];
    tauC = zeros(M, 2 + size(lp,1));
    tauC(:,2) = 1;
    for q = 1:size(lp,1)
        den = B(:,lp(q,1)) - B(:,lp(q,2));
        tau = (A(:,lp(q,2)) - A(:,lp(q,1))) ./ den;
        tau(~isfinite(tau) | tau < 0 | tau > 1) = 0;   % 0 is already a candidate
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


function v = minOrNaN(x)
    x = x(isfinite(x));
    if isempty(x); v = NaN; else; v = min(x); end
end


function [w,h,ovrw,ovrh] = pkgMarginDimsLocal(sizeCode, safetyFactor)
% Exact copy of pkgMarginDims in the V4o2 optimizers / verifikasiTabrakanMarginV2o.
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
