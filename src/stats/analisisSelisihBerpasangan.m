function S = analisisSelisihBerpasangan(A, B, varargin)
% ANALISISSELISIHBERPASANGAN  Paired-difference report (Reviewer 1 point 4D,
% also the "figures of merit" table asked by Reviewer 3).
%
%   S = analisisSelisihBerpasangan(A, B, 'Name', value, ...)
%
%   A : n x 1 baseline values per run   (e.g. CPU of standard GWO)
%   B : n x 1 treatment values per run  (e.g. CPU of GWO-CG), same run order
%   d_r = A_r - B_r   (> 0  means B is smaller, i.e. faster / shorter)
%
% Options
%   'nBoot'       bootstrap resamples (default 10000)
%   'alpha'       two-sided level for CIs (default 0.05)
%   'eqMarginPct' equivalence margin for TOST, percent (default 2)
%   'seed'        bootstrap seed (default 20260101); global RNG is restored
%   'label'       text label stored in S.Comparison
%
% Output S : struct with SCALAR fields only (struct2table-friendly)
%   N, MeanA, SDA, MeanB, SDB
%   MeanDiff, SDDiff, MedianDiff                       (units of A,B)
%   HL, HL_lo, HL_hi        Hodges-Lehmann estimate of d with CI
%   RelMeanPct, Rel_lo, Rel_hi   mean of 100*(A-B)/A with bootstrap CI
%   SpeedupGeo, Speedup_lo, Speedup_hi   exp(mean(log(A/B))) with bootstrap CI
%   pWilcoxon, rRankBiserial
%   pTOST, Equivalent       nonparametric TOST on log(A/B) with
%                           bounds +/- log(1 + eqMarginPct/100)
%   AllZero                 true if every d_r == 0 (identical results)

    o.nBoot = 10000; o.alpha = 0.05; o.eqMarginPct = 2;
    o.seed = 20260101; o.label = '';
    for k = 1:2:numel(varargin)
        o.(varargin{k}) = varargin{k+1};
    end

    A = A(:); B = B(:);
    ok = isfinite(A) & isfinite(B);
    A = A(ok); B = B(ok);
    n = numel(A);
    d = A - B;

    S.Comparison = char(o.label);
    S.N = n;
    S.MeanA = mean(A); S.SDA = std(A);
    S.MeanB = mean(B); S.SDB = std(B);
    S.MeanDiff = mean(d); S.SDDiff = std(d); S.MedianDiff = median(d);

    S.AllZero = all(d == 0);
    pos = all(A > 0) && all(B > 0);

    % ---- Hodges-Lehmann estimator and distribution-free CI ----
    [S.HL, S.HL_lo, S.HL_hi] = hodgesLehmann(d, o.alpha);

    % ---- bootstrap CIs (relative difference and geometric speed-up) ----
    rel = 100*(A - B)./A;
    rel(~isfinite(rel)) = 0;
    S.RelMeanPct = mean(rel);
    if pos
        lr = log(A./B);
    else
        lr = nan(n,1);
    end

    if S.AllZero || n < 2
        S.Rel_lo = S.RelMeanPct; S.Rel_hi = S.RelMeanPct;
        S.SpeedupGeo = 1; S.Speedup_lo = 1; S.Speedup_hi = 1;
    else
        s0 = rng;
        rng(o.seed, 'twister');
        idx = randi(n, n, o.nBoot);
        bRel = sort(mean(rel(idx), 1));
        bLr  = sort(mean(lr(idx), 1));
        rng(s0);
        [S.Rel_lo, S.Rel_hi] = pctCI(bRel, o.alpha);
        S.SpeedupGeo = exp(mean(lr));
        [lo, hi] = pctCI(bLr, o.alpha);
        S.Speedup_lo = exp(lo); S.Speedup_hi = exp(hi);
    end

    % ---- Wilcoxon signed-rank + matched-pairs rank-biserial ----
    if S.AllZero
        S.pWilcoxon = 1; S.rRankBiserial = 0;
    else
        S.pWilcoxon = srTest(d, 'both');
        nz = d ~= 0; dn = d(nz); rr = tiedrankLocal(abs(dn));
        Wp = sum(rr(dn > 0)); Wn = sum(rr(dn < 0));
        S.rRankBiserial = (Wp - Wn)/(Wp + Wn);
    end

    % ---- TOST equivalence on the log ratio ----
    delta = log(1 + o.eqMarginPct/100);
    if S.AllZero
        S.pTOST = 0;
    elseif ~pos
        S.pTOST = NaN;
    else
        p1 = srTest(lr + delta, 'right');   % H0: median(lr) <= -delta
        p2 = srTest(lr - delta, 'left');    % H0: median(lr) >= +delta
        S.pTOST = max(p1, p2);
    end
    S.Equivalent = S.pTOST < o.alpha;
    S.EqMarginPct = o.eqMarginPct;
end


function [lo, hi] = pctCI(sortedVals, alpha)
    m = numel(sortedVals);
    lo = sortedVals(max(1, floor(alpha/2*m)));
    hi = sortedVals(min(m, ceil((1 - alpha/2)*m)));
end


function [hl, lo, hi] = hodgesLehmann(d, alpha)
% HL = median of Walsh averages; CI from the signed-rank distribution
% (normal approximation, standard for n > 20).
    n = numel(d);
    [I, J] = find(triu(true(n)));
    W = sort((d(I) + d(J))/2);
    N = numel(W);
    hl = median(W);
    z = sqrt(2)*erfinv(1 - alpha);
    k = floor(n*(n+1)/4 - z*sqrt(n*(n+1)*(2*n+1)/24));
    k = max(1, min(k, N));
    lo = W(k);
    hi = W(N - k + 1);
end


function p = srTest(x, tail)
% Wilcoxon signed-rank test of median(x) = 0. Uses MATLAB's signrank when
% available; otherwise a normal approximation with tie and continuity
% correction (same as signrank 'approximate', which MATLAB uses for n > 15).
    x = x(:);
    if exist('signrank', 'file') == 2
        p = signrank(x, 0, 'tail', tail);
        return;
    end
    x = x(x ~= 0);
    n = numel(x);
    if n == 0; p = 1; return; end
    r = tiedrankLocal(abs(x));
    Wp = sum(r(x > 0));
    mu = n*(n+1)/4;
    [~,~,g] = unique(abs(x));
    tcnt = accumarray(g, 1);
    v = n*(n+1)*(2*n+1)/24 - sum(tcnt.^3 - tcnt)/48;
    switch tail
        case 'both'
            z = (Wp - mu - 0.5*sign(Wp - mu))/sqrt(v);
            p = min(1, erfc(abs(z)/sqrt(2)));
        case 'right'
            z = (Wp - mu - 0.5)/sqrt(v);
            p = 0.5*erfc(z/sqrt(2));
        case 'left'
            z = (Wp - mu + 0.5)/sqrt(v);
            p = 0.5*erfc(-z/sqrt(2));
    end
end


function r = tiedrankLocal(x)
    x = x(:);
    [xs, ord] = sort(x);
    n = numel(x);
    rs = (1:n)';
    k = 1;
    while k <= n
        m = k;
        while m < n && xs(m+1) == xs(k); m = m + 1; end
        rs(k:m) = (k + m)/2;
        k = m + 1;
    end
    r = zeros(n,1);
    r(ord) = rs;
end
