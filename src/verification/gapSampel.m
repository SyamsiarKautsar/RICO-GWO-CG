function G = gapSampel(X, Y, t, sizes, safetyFactor)
% GAPSAMPEL  Minimum axis-separation gap between every package pair on
% SAMPLED trajectories (reference or actual FSTC trajectories).
% Uses exactly the same gap definition as cekKontinuEksak:
%   g = max(gx, gy),  g <= 0  <=> footprints overlap/touch.
%
% INPUT
%   X, Y         : n x T positions in CELL units (NaN = package not present)
%   t            : 1 x T time vector [s]
%   sizes        : 1 x n package size codes (1 = S, 3 = M)
%   safetyFactor : gamma (default 0)
%
% OUTPUT G (lengths in cell units)
%   .gapPhys, .gapMargin : n x n minimum gap (NaN = never co-present)
%   .tMinPhys            : n x n time of the physical minimum
%   .nFramePhys          : n x n number of samples with physical gap <= 0
%   .minGapPhys, .minGapMargin, .physOK, .marginOK
%   .gapPhysTrace        : 1 x T  min physical gap over all pairs at each t

    if nargin < 5 || isempty(safetyFactor); safetyFactor = 0; end
    n = size(X,1);
    t = t(:)';

    dimsP = zeros(n,4); dimsM = zeros(n,4);
    for i = 1:n
        [dimsP(i,1),dimsP(i,2),dimsP(i,3),dimsP(i,4)] = pkgDims(sizes(i), 0);
        [dimsM(i,1),dimsM(i,2),dimsM(i,3),dimsM(i,4)] = pkgDims(sizes(i), safetyFactor);
    end

    gapP = nan(n); gapM = nan(n); tMin = nan(n); nFr = zeros(n);
    trace = inf(1, numel(t));

    for i = 1:n-1
        for j = i+1:n
            valid = ~isnan(X(i,:)) & ~isnan(X(j,:));
            if ~any(valid); continue; end
            gP = pairGap(X(i,:),Y(i,:),X(j,:),Y(j,:),dimsP(i,:),dimsP(j,:));
            gM = pairGap(X(i,:),Y(i,:),X(j,:),Y(j,:),dimsM(i,:),dimsM(j,:));
            gP(~valid) = inf; gM(~valid) = inf;

            [v,k] = min(gP);
            gapP(i,j) = v; gapP(j,i) = v;
            tMin(i,j) = t(k); tMin(j,i) = t(k);
            v = min(gM);
            gapM(i,j) = v; gapM(j,i) = v;
            c = sum(gP <= 0);
            nFr(i,j) = c; nFr(j,i) = c;
            trace = min(trace, gP);
        end
    end
    trace(isinf(trace)) = NaN;

    U = triu(true(n),1);
    G.gapPhys = gapP;
    G.gapMargin = gapM;
    G.tMinPhys = tMin;
    G.nFramePhys = nFr;
    G.minGapPhys = minOrNaN(gapP(U));
    G.minGapMargin = minOrNaN(gapM(U));
    G.physOK = ~any(gapP(U) <= 0);
    G.marginOK = ~any(gapM(U) <= 0);
    G.gapPhysTrace = trace;
end


function g = pairGap(xi,yi,xj,yj,di,dj)
    ai = -di(3); bi = -di(3)+di(1); aj = -dj(3); bj = -dj(3)+dj(1);
    ci = -di(4); ei = -di(4)+di(2); cj = -dj(4); ej = -dj(4)+dj(2);
    gx = max((xj+aj) - (xi+bi), (xi+ai) - (xj+bj));
    gy = max((yj+cj) - (yi+ei), (yi+ci) - (yj+ej));
    g = max(gx, gy);
end


function v = minOrNaN(x)
    x = x(isfinite(x));
    if isempty(x); v = NaN; else; v = min(x); end
end


function [w,h,ovrw,ovrh] = pkgDims(sizeCode, safetyFactor)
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
