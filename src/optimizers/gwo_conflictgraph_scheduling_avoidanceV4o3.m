function [bestSol, bestFitness, history, info] = gwo_conflictgraph_scheduling_avoidanceV4o3(hasil, varargin)
% GWO_CONFLICTGRAPH_SCHEDULING_AVOIDANCEV4O3
% V4o3 (RICO revision) vs V4o2: (1) the conflict-graph construction time is
% recorded in info.graphBuildTime; (2) the final fitness is ALWAYS
% re-evaluated after the global delay shift, exactly as in
% gwo_scheduling_avoidanceV4o3 (V4o2 re-evaluated only if shift > 0).
% Search trajectory and returned schedule are unchanged.
%
% Ablation variant: STANDARD GWO + STATIC CONFLICT GRAPH (CG)
%
% Mekanisme pencarian tetap standard GWO:
%   a(t)  : menurun linear dari 2 menuju 0
%   X1    = X_alpha - A1 .* abs(C1 .* X_alpha - X)
%   X2    = X_beta  - A2 .* abs(C2 .* X_beta  - X)
%   X3    = X_delta - A3 .* abs(C3 .* X_delta - X)
%   Xnew  = (X1 + X2 + X3) / 3
%
% TIDAK ADA:
%   - kappa
%   - conflict-adaptive a_i
%   - lambda / leaderCollisionWeight
%   - package-wise adaptive leader weighting
%   - analytical freezing paket degree = 0
%
% SATU-SATUNYA perbedaan terhadap baseline GWO:
% collision checking pada fitness hanya dilakukan untuk pasangan paket
% yang lolos conservative static conflict-graph screening.
%
% Encoding/objective sama dengan baseline:
%   X = [tstart_1 ... tstart_n, vscale_1 ... vscale_n]
%   fitness = wCollision*collisionCount + wMakespan*makespan
%
% Conflict graph dibangun sekali dari fixed Q-Learning paths menggunakan
% swept AABB + safety margin yang sama dengan fitness.
%
% Name-value options:
%   swarmSize, maxIter, tstartMax, vscaleMin, vscaleMax,
%   vNom, cellSize, dt, tCap, wCollision, wMakespan,
%   safetyFactor, seed, verbose, useConflictPruning
%
% Fair ablation requires the same paths, seeds, bounds, population,
% iterations, dt, safetyFactor, and objective weights as standard GWO.

    %% 0) PARAMETERS
    p = defaultParams();

    if ~isempty(varargin)
        if mod(numel(varargin),2) ~= 0
            error('Parameter opsional harus berupa pasangan nama-nilai.');
        end
        for k = 1:2:numel(varargin)
            name = varargin{k};
            if ~ischar(name) && ~isstring(name)
                error('Nama parameter harus berupa char/string.');
            end
            p.(char(name)) = varargin{k+1};
        end
    end

    if ~isempty(p.seed)
        rng(p.seed);
    end

    %% 1) COMMON FOCC MODEL
    n = hasil.n;
    sGrid = linspace(0,1,hasil.Nt);
    L = hasil.L(:)';

    if isfield(p,'TfNomMax')
        warning(['Parameter TfNomMax sudah tidak dipakai. Tnom dihitung dari ', ...
                 'vNom (%.1f cm/s) dan cellSize (%.1f cm).'], ...
                 p.vNom, p.cellSize);
    end

    vref = p.vNom / p.cellSize;      % [cell/s]
    Tnom = L / vref;                 % [s]

    nGenes = 2*n;
    lb = [zeros(1,n),            p.vscaleMin*ones(1,n)];
    ub = [p.tstartMax*ones(1,n), p.vscaleMax*ones(1,n)];

    %% 2) STATIC CONFLICT GRAPH
    % Satu-satunya mekanisme tambahan terhadap standard GWO.
    tGraph = tic;
    graphData = buildConflictGraph(hasil, p.safetyFactor, p.useConflictPruning);
    graphBuildTime = toc(tGraph);

    if p.verbose
        fprintf('\n=== GWO + Conflict Graph Scheduling ===\n');
        fprintf('Population = %d | Iterations = %d\n', p.swarmSize, p.maxIter);
        fprintf('Conflict graph: %d/%d candidate pairs (reduction %.1f%%)\n', ...
            graphData.nCandidatePairs, graphData.nAllPairs, ...
            graphData.pairReductionPct);
        fprintf('Conflict degree per package: ');
        fprintf('%d ', graphData.degree);
        fprintf('\n\n');
    end

    %% 3) INITIALIZATION -- standard GWO
    X = lb + rand(p.swarmSize,nGenes).*(ub-lb);
    fitX = zeros(p.swarmSize,1);
    collisionX = zeros(p.swarmSize,1);

    for k = 1:p.swarmSize
        [fitX(k), collisionX(k)] = evaluateCandidateCG( ...
            X(k,:), hasil, Tnom, sGrid, p, graphData);
    end

    [fitSorted,idxSorted] = sort(fitX);

    Xalpha = X(idxSorted(1),:);
    fitAlpha = fitSorted(1);
    collAlpha = collisionX(idxSorted(1));

    Xbeta = X(idxSorted(2),:);
    fitBeta = fitSorted(2);
    collBeta = collisionX(idxSorted(2));

    Xdelta = X(idxSorted(3),:);
    fitDelta = fitSorted(3);
    collDelta = collisionX(idxSorted(3));

    history = zeros(1,p.maxIter);

    % Iterasi pertama ketika populasi menghasilkan minimal satu kandidat
    % feasible. Iterasi 0 berarti sudah ada pada populasi awal.
    if any(collisionX == 0)
        firstFeasibleIter = 0;
    else
        firstFeasibleIter = NaN;
    end

    %% 4) STANDARD GWO MAIN LOOP
    for iter = 1:p.maxIter

        % Standard linear convergence factor. No kappa/rho adaptation.
        a = 2 - iter*(2/max(1,p.maxIter));

        for k = 1:p.swarmSize

            % Alpha-guided candidate
            r1 = rand(1,nGenes); r2 = rand(1,nGenes);
            A1 = 2*a*r1 - a; C1 = 2*r2;
            Dalpha = abs(C1.*Xalpha - X(k,:));
            X1 = Xalpha - A1.*Dalpha;

            % Beta-guided candidate
            r1 = rand(1,nGenes); r2 = rand(1,nGenes);
            A2 = 2*a*r1 - a; C2 = 2*r2;
            Dbeta = abs(C2.*Xbeta - X(k,:));
            X2 = Xbeta - A2.*Dbeta;

            % Delta-guided candidate
            r1 = rand(1,nGenes); r2 = rand(1,nGenes);
            A3 = 2*a*r1 - a; C3 = 2*r2;
            Ddelta = abs(C3.*Xdelta - X(k,:));
            X3 = Xdelta - A3.*Ddelta;

            % STANDARD GWO: equal contribution from alpha/beta/delta.
            Xnew = (X1 + X2 + X3)/3;
            X(k,:) = min(max(Xnew,lb),ub);
        end

        % Fitness uses ONLY conflict-graph candidate pairs.
        for k = 1:p.swarmSize
            [fitX(k), collisionX(k)] = evaluateCandidateCG( ...
                X(k,:), hasil, Tnom, sGrid, p, graphData);
        end

        % Best-so-far / elitist leader retention, same as GWO V4b.
        gabungX = [Xalpha; Xbeta; Xdelta; X];
        gabungFit = [fitAlpha; fitBeta; fitDelta; fitX];
        gabungColl = [collAlpha; collBeta; collDelta; collisionX];

        [fitSorted,idxSorted] = sort(gabungFit);

        id = idxSorted(1);
        Xalpha = gabungX(id,:);
        fitAlpha = fitSorted(1);
        collAlpha = gabungColl(id);

        id = idxSorted(2);
        Xbeta = gabungX(id,:);
        fitBeta = fitSorted(2);
        collBeta = gabungColl(id);

        id = idxSorted(3);
        Xdelta = gabungX(id,:);
        fitDelta = fitSorted(3);
        collDelta = gabungColl(id);

        history(iter) = fitAlpha;

        if isnan(firstFeasibleIter) && any(collisionX == 0)
            firstFeasibleIter = iter;
        end

        if p.verbose && (mod(iter,10)==0 || iter==1 || iter==p.maxIter)
            fprintf('  Iter %4d/%4d | best = %.3f | collision = %d\n', ...
                iter, p.maxIter, fitAlpha, collAlpha);
        end
    end

    %% 5) OUTPUT
    bestSol = Xalpha;
    bestFitness = fitAlpha;

    info.tstart = bestSol(1:n);
    info.vscale = bestSol(n+1:2*n);
    info.Tnom = Tnom;
    info.finish = info.tstart + Tnom./info.vscale;
    info.makespan = max(info.finish);

    %% 5b) GLOBAL START-DELAY SHIFT
    % Kept identical in spirit to GWO/CA-GWO V4b for fair ablation.
    % Fitness is re-evaluated after shifting because collision evaluation
    % uses a discrete time grid.
    collisionCountBeforeShift = collAlpha;

    info.delayShift = min(info.tstart);

    if info.delayShift > 0
        info.tstart = info.tstart - info.delayShift;
        info.finish = info.tstart + Tnom./info.vscale;
        info.makespan = max(info.finish);
        bestSol(1:n) = info.tstart;

        if p.verbose
            fprintf(['Global start-delay shift applied: -%.3f s. ', ...
                     'Fitness re-evaluated after shifting.\n'], ...
                     info.delayShift);
        end
    end

    % Final evaluation after the shift, always (same as GWO V4o3).
    [bestFitness, collAlpha] = evaluateCandidateCG( ...
        bestSol, hasil, Tnom, sGrid, p, graphData);

    %% 6) DIAGNOSTICS
    info.method = 'GWO+CG';
    info.collisionCountBeforeShift = collisionCountBeforeShift;
    info.collisionCount = collAlpha;
    info.firstFeasibleIter = firstFeasibleIter;
    info.internalMarginFeasible = (collAlpha == 0);
    info.delayShiftChangedCollision = ...
        (collAlpha ~= collisionCountBeforeShift);
    info.conflictPairs = graphData.pairs;
    info.conflictDegree = graphData.degree;
    info.conflictRho = graphData.rho;  % diagnostic only; never used by search
    info.nCandidatePairs = graphData.nCandidatePairs;
    info.nAllPairs = graphData.nAllPairs;
    info.pairReductionPct = graphData.pairReductionPct;
    info.useConflictPruning = p.useConflictPruning;
    info.graphBuildTime = graphBuildTime;
    info.swarmSize = p.swarmSize;
    info.maxIter = p.maxIter;
    info.safetyFactor = p.safetyFactor;
    info.dt = p.dt;
    info.tCap = p.tCap;

    %% 7) PRINT RESULTS
    if p.verbose
        fprintf('\n=== Hasil GWO + Conflict Graph ===\n');
        fprintf('%-6s %-10s %-10s %-10s %-8s\n', ...
            'Paket','tstart(s)','vscale','finish(s)','degree');

        for i = 1:n
            fprintf('P%-5d %-10.3f %-10.3f %-10.3f %-8d\n', ...
                i, info.tstart(i), info.vscale(i), ...
                info.finish(i), graphData.degree(i));
        end

        fprintf('Makespan = %.3f s\n', info.makespan);
        fprintf('Fitness terbaik = %.3f\n', bestFitness);
        fprintf('Collision count = %d\n', info.collisionCount);
        fprintf('Candidate collision pairs = %d/%d (reduction %.1f%%)\n', ...
            graphData.nCandidatePairs, graphData.nAllPairs, ...
            graphData.pairReductionPct);
        fprintf('First feasible iteration = %g\n', firstFeasibleIter);
    end
end


%% ========================================================================
% DEFAULT PARAMETERS
% =========================================================================
function p = defaultParams()
    p.swarmSize = 60;
    p.maxIter = 150;
    p.tstartMax = 8;
    p.vscaleMin = 0.3;
    p.vscaleMax = 1.4;
    p.vNom = 40;          % [cm/s]
    p.cellSize = 20;      % [cm]
    p.dt = 0.01;      % validated temporal resolution for fitness evaluation
    p.tCap = Inf;      % evaluate the complete candidate makespan
    p.wCollision = 1000;
    p.wMakespan = 1;
    p.safetyFactor = 0.10;  % current study safety factor
    p.seed = [];
    p.verbose = true;
    p.useConflictPruning = true;
end


%% ========================================================================
% FITNESS EVALUATION USING CONFLICT-GRAPH CANDIDATE PAIRS
% =========================================================================
function [fit, collisionCount] = evaluateCandidateCG( ...
    chrom, hasil, Tnom, sGrid, p, graphData)

    n = hasil.n;
    tstart = chrom(1:n);
    vscale = chrom(n+1:2*n);
    finish = tstart + Tnom./vscale;
    makespan = max(finish);

    tVec = 0:p.dt:min(p.tCap,makespan);
    nT = numel(tVec);

    % Package positions
    Xpos = nan(n,nT);
    Ypos = nan(n,nT);

    for i = 1:n
        mask = (tVec >= tstart(i)) & (tVec <= finish(i));

        if any(mask)
            sFrac = zeros(1,nT);
            sFrac(mask) = (tVec(mask)-tstart(i))*vscale(i)/Tnom(i);
            sFrac = min(max(sFrac,0),1);

            xAll = interp1(sGrid, hasil.pathX{i}, sFrac, 'linear');
            yAll = interp1(sGrid, hasil.pathY{i}, sFrac, 'linear');

            Xpos(i,mask) = xAll(mask);
            Ypos(i,mask) = yAll(mask);
        end
    end

    % Collision checking only on conflict-graph candidate pairs.
    collisionCount = 0;
    pairs = graphData.pairs;
    dims = graphData.dims;

    for e = 1:size(pairs,1)
        i = pairs(e,1);
        j = pairs(e,2);

        wi = dims(i,1); hi = dims(i,2);
        ovrwi = dims(i,3); ovrhi = dims(i,4);

        wj = dims(j,1); hj = dims(j,2);
        ovrwj = dims(j,3); ovrhj = dims(j,4);

        validMask = ~isnan(Xpos(i,:)) & ~isnan(Xpos(j,:));

        xs = max(Xpos(i,:)-ovrwi, Xpos(j,:)-ovrwj);
        xe = min(Xpos(i,:)-ovrwi+wi, Xpos(j,:)-ovrwj+wj);
        ys = max(Ypos(i,:)-ovrhi, Ypos(j,:)-ovrhj);
        ye = min(Ypos(i,:)-ovrhi+hi, Ypos(j,:)-ovrhj+hj);

        collideMask = validMask & (xe-xs >= 0) & (ye-ys >= 0);
        collisionCount = collisionCount + sum(collideMask);
    end

    fit = p.wCollision*collisionCount + p.wMakespan*makespan;
end


%% ========================================================================
% STATIC CONFLICT GRAPH
% =========================================================================
function graphData = buildConflictGraph(hasil, safetyFactor, useConflictPruning)

    n = hasil.n;

    % Package dimensions including SAME safety margin as fitness.
    dims = zeros(n,4);
    for i = 1:n
        [dims(i,1), dims(i,2), dims(i,3), dims(i,4)] = ...
            pkgMarginDims(hasil.sizes(i), safetyFactor);
    end

    allPairs = nchoosek(1:n,2);
    keep = true(size(allPairs,1),1);

    if useConflictPruning
        for e = 1:size(allPairs,1)
            i = allPairs(e,1);
            j = allPairs(e,2);

            keep(e) = sweptPathsMayOverlap( ...
                hasil.pathX{i}, hasil.pathY{i}, dims(i,:), ...
                hasil.pathX{j}, hasil.pathY{j}, dims(j,:));
        end
    end

    pairs = allPairs(keep,:);

    % Degree is diagnostic ONLY. It never changes the GWO search update.
    degree = zeros(1,n);
    for e = 1:size(pairs,1)
        degree(pairs(e,1)) = degree(pairs(e,1)) + 1;
        degree(pairs(e,2)) = degree(pairs(e,2)) + 1;
    end

    if max(degree) > 0
        rho = degree/max(degree);
    else
        rho = zeros(1,n);
    end

    nAll = size(allPairs,1);
    nCand = size(pairs,1);

    if nAll > 0
        reduction = 100*(1-nCand/nAll);
    else
        reduction = 0;
    end

    graphData.pairs = pairs;
    graphData.degree = degree;
    graphData.rho = rho;
    graphData.dims = dims;
    graphData.nAllPairs = nAll;
    graphData.nCandidatePairs = nCand;
    graphData.pairReductionPct = reduction;
end


%% ========================================================================
% CONSERVATIVE PATH-PAIR SCREENING
% =========================================================================
function tf = sweptPathsMayOverlap(xi, yi, dimi, xj, yj, dimj)

    xi = xi(:); yi = yi(:);
    xj = xj(:); yj = yj(:);

    validI = isfinite(xi) & isfinite(yi);
    validJ = isfinite(xj) & isfinite(yj);

    xi = xi(validI); yi = yi(validI);
    xj = xj(validJ); yj = yj(validJ);

    if isempty(xi) || isempty(xj)
        tf = false;
        return;
    end

    [iMinX,iMaxX,iMinY,iMaxY] = segmentSweptBoxes(xi,yi,dimi);
    [jMinX,jMaxX,jMinY,jMaxY] = segmentSweptBoxes(xj,yj,dimj);

    overlapX = bsxfun(@ge,iMaxX,jMinX') & ...
               bsxfun(@ge,jMaxX',iMinX);

    overlapY = bsxfun(@ge,iMaxY,jMinY') & ...
               bsxfun(@ge,jMaxY',iMinY);

    tf = any(any(overlapX & overlapY));
end


%% ========================================================================
% SWEPT AABB FOR EACH PATH SEGMENT
% =========================================================================
function [minX,maxX,minY,maxY] = segmentSweptBoxes(x,y,dim)

    w = dim(1); h = dim(2);
    ovrw = dim(3); ovrh = dim(4);

    if numel(x) == 1
        x1 = x; x2 = x;
        y1 = y; y2 = y;
    else
        x1 = x(1:end-1); x2 = x(2:end);
        y1 = y(1:end-1); y2 = y(2:end);
    end

    minX = min(x1,x2) - ovrw;
    maxX = max(x1,x2) - ovrw + w;
    minY = min(y1,y2) - ovrh;
    maxY = max(y1,y2) - ovrh + h;
end


%% ========================================================================
% PACKAGE FOOTPRINT + SAFETY MARGIN
% =========================================================================
function [w,h,ovrw,ovrh] = pkgMarginDims(sizeCode,safetyFactor)

    % Same footprint convention as current GWO/CA-GWO V4b.
    if sizeCode == 1
        w = 1.1; h = 1.1;
        ovrw = 0.55; ovrh = 0.55;

    elseif sizeCode == 3
        w = 2.1; h = 1.1;
        ovrw = 1.05; ovrh = 0.55;

    else
        w = 2.1; h = 2.1;
        ovrw = 1.05; ovrh = 1.05;
    end

    diagv = sqrt(w^2+h^2);
    extra = safetyFactor*diagv;

    ovrw = ovrw + extra;
    ovrh = ovrh + extra;
    w = w + 2*extra;
    h = h + 2*extra;
end
