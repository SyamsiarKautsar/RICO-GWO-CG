%% ========================================================================
%  CEK_KONTINU_EXPA
%  Exact continuous-time check (cekKontinuEksak) of the 200 GWO-CG schedules
%  of the conflict-density layouts A1-A4, and exact minimum gap of every
%  co-present pair whose co-presence is shorter than dt, over all 400 GWO-CG
%  schedules. Backs Section S7.1 and Table S7.2 of Supplementary Note S7.
%
%  Location: run/. Callable by name after setup_path, from any folder. Reads
%    results/expA/EksperimenA_Results.mat
%    results/scen*/Validation_Results_rev.mat
% ========================================================================
gamma = 0.10; dt = 0.01; cellCm = 20;
resDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
scen = {'scenI','scenII','scenIII','scenIV'};
cases = {};                                   % {name, hasil, 1 x nRuns cell}
for s = 1:numel(scen)
    S = load(fullfile(resDir, scen{s}, 'Validation_Results_rev.mat'), 'hasil', 'infoAll');
    cases(end+1,:) = {scen{s}, S.hasil, S.infoAll(:,6)}; %#ok<SAGROW> % column 6 = GWO-CG
end
A = load(fullfile(resDir,'expA','EksperimenA_Results.mat'), 'layouts', 'hasilAll', 'physCG', 'strictCG');
for L = 1:numel(A.layouts)
    cases(end+1,:) = {A.layouts(L).name, A.hasilAll{L}, A.layouts(L).infoRun(:,2)}; %#ok<SAGROW> % column 2 = GWO-CG
end
nCo = 0; nShort = 0;
for c = 1:size(cases,1)
    h = cases{c,2}; info = cases{c,3}; nR = numel(info);
    physOK = false(nR,1); margOK = false(nR,1);
    for r = 1:nR
        R = cekKontinuEksak(h, info{r}, gamma);
        physOK(r) = R.physOK; margOK(r) = R.marginOK;
        ts = info{r}.tstart(:); tf = ts + info{r}.Tnom(:)./info{r}.vscale(:);
        for i = 1:h.n-1
            for j = i+1:h.n
                d = min(tf(i),tf(j)) - max(ts(i),ts(j));
                if d > 0
                    nCo = nCo + 1;
                    if d < dt
                        nShort = nShort + 1;
                        fprintf('   short pair: %s run %d P%d-P%d  %.6f s  min. gap %.1f cm\n', ...
                            cases{c,1}, r, i, j, d, cellCm*R.gapPhys(i,j));
                    end
                end
            end
        end
    end
    fprintf('%-8s contact runs %2d | runs with margin violation %2d', cases{c,1}, sum(~physOK), sum(~margOK));
    if c > numel(scen)
        L = c - numel(scen);
        fprintf(' | sampled: %2d and %2d, same contact runs = %d', sum(~A.physCG(:,L)), ...
            sum(~A.strictCG(:,L)), isequal(~physOK, ~logical(A.physCG(:,L))));
    end
    fprintf('\n');
end
fprintf('co-present pairs %d, shorter than dt %d\n', nCo, nShort);
