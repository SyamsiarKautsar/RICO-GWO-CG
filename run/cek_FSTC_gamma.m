%% ========================================================================
%  CEK_FSTC_GAMMA
%  Reviewer 1 point 1 / point 6: does a SMALLER safety factor still give
%  contact-free ACTUAL (closed-loop FSTC) trajectories?
%
%  For each gamma, GWO-CG (V4o3) is re-optimised for nRuns seeds and every
%  resulting schedule is simulated with the multi-package FSTC. Contact is
%  judged on the PHYSICAL footprint (22 x 22 / 42 x 22 cm), independent of
%  gamma.
%
%  Requires: Validation_Results_rev.mat of the scenario (for hasil, Npop,
%  Tmax, dt), gwo_conflictgraph_scheduling_avoidanceV4o3, simulasiFSTC_multi,
%  cekKontinuEksak, gapSampel, sugenotype1_FTSC.fis.
%  Runtime: about nRuns x numel(gammaList) x (optimisation + FSTC).
% ========================================================================
clear; clc; close all;

resultFile = '';                 % '' = file dialog
gammaList  = [0 0.05 0.10];
nRuns      = 50;
fstcOpts   = {'fis','sugenotype1_FTSC.fis','fisLUT',true,'dt',1e-3, ...
              'tTail',1.0,'holdBeforeStart',true,'exitTol',0.02};

if isempty(resultFile)
    [f, pth] = uigetfile('*.mat','Select Validation_Results_rev.mat');
    resultFile = fullfile(pth, f);
end
S = load(resultFile);
hasil = S.hasil;
outDir = fullfile(fileparts(resultFile), 'Poin1');
if ~exist(outDir,'dir'); mkdir(outDir); end
logFile = fullfile(outDir, sprintf('log_FSTC_gamma_%s.txt', S.scen));
if exist(logFile,'file'); delete(logFile); end
diary(logFile);
fprintf('Scenario %s | gamma list = %s | %d runs each\n', S.scen, mat2str(gammaList), nRuns);

rows = [];
for g = gammaList
    for r = 1:nRuns
        [~, ~, ~, info] = gwo_conflictgraph_scheduling_avoidanceV4o3(hasil, ...
            'swarmSize', S.Npop, 'maxIter', S.Tmax, 'seed', r, ...
            'safetyFactor', g, 'dt', S.fitnessDt, 'tCap', S.fitnessTCap, ...
            'useConflictPruning', true, 'verbose', false);
        Rr = cekKontinuEksak(hasil, info, 0);              % physical, reference
        F  = simulasiFSTC_multi(hasil, info, fstcOpts{:});

        Xa = F.X; Ya = F.Y; Xa(~F.presRef) = NaN; Ya(~F.presRef) = NaN;
        Gref = gapSampel(Xa, Ya, F.t, hasil.sizes, 0);
        Xb = F.X; Yb = F.Y; Xb(~F.presArr) = NaN; Yb(~F.presArr) = NaN;
        Garr = gapSampel(Xb, Yb, F.t, hasil.sizes, 0);

        row.Gamma = g; row.Run = r;
        row.Makespan = info.makespan;
        row.InternalCollisionCount = info.collisionCount;
        row.MinRefGap_cm = 20*Rr.minGapPhys;
        row.MinActGapRef_cm = 20*Gref.minGapPhys;
        row.MinActGapArr_cm = 20*Garr.minGapPhys;
        row.ContactRef = double(~Gref.physOK);
        row.ContactArr = double(~Garr.physOK);
        row.MaxTrackErr_cm = max(F.maxErr_cm);
        rows = [rows; row]; %#ok<AGROW>
    end
    fprintf('  gamma = %.2f done\n', g);
end

T = struct2table(rows);
summ = groupsummary(T, 'Gamma', {'mean','min'}, ...
    {'Makespan','MinRefGap_cm','MinActGapRef_cm','MinActGapArr_cm','MaxTrackErr_cm'});
cnt  = groupsummary(T, 'Gamma', 'sum', {'ContactRef','ContactArr'});
summ.RunsWithContactRef = cnt.sum_ContactRef;
summ.RunsWithContactArr = cnt.sum_ContactArr;
disp(summ);

writetable(T,    fullfile(outDir, sprintf('H_FSTC_Gamma_Raw_%s.csv', S.scen)));
writetable(summ, fullfile(outDir, sprintf('H_FSTC_Gamma_Summary_%s.csv', S.scen)));

figure('Color','w');
boxplot(T.MinActGapArr_cm, T.Gamma); hold on; yline(0,'r-','LineWidth',1.2);
xlabel('Safety factor \gamma'); ylabel('Min actual physical gap, FSTC (cm)'); grid on;
title(sprintf('Closed-loop clearance vs \\gamma (%s, %d runs)', S.scen, nRuns));
exportgraphics(gcf, fullfile(outDir, sprintf('H_FSTC_Gamma_%s.png', S.scen)), 'Resolution', 300);
diary off;