# results/noise/

Output of `run/modul_rev_4w_10pack_FSTC_noise.m`, Scenario IV, GWO-CG schedules.
Four files, one per combination of schedule and velocity-filter time constant:

| File | Schedule | `NZ.tauV` | Used for |
|---|---|---|---|
| `..._run01_tv010_results.mat` | run 1, representative (median makespan) | 0.10 s | Table 17, Figure 27 |
| `..._run13_tv010_results.mat` | run 13, tightest (minimum actual gap) | 0.10 s | Table 17, Figure 27 |
| `..._run01_tv003_results.mat` | run 1 | 0.03 s | filter sensitivity case |
| `..._run13_tv003_results.mat` | run 13 | 0.03 s | filter sensitivity case |

Together these are the 484 simulations reported in Section 3.2.8:
2 schedules x 2 filter constants x (1 noise-free run + 4 noise levels x 30 realizations).

Every file stores its own settings, so the four can always be told apart:

```matlab
S = load('noise_FSTC_scenIV_GWOCG_run13_tv010_results.mat');
S.runSel          % 1 or 13
S.NZ.tauV         % 0.10 or 0.03
S.NZ.sigmaList    % [0 0.005 0.01 0.02 0.03] m, that is 0 to 3 cm
S.T_sum(:, {'sigma_cm','emax_mean_cm','clMin_mean_cm'})
```

The last line reproduces Table 17. For run 13 at `tauV = 0.10` it returns
2.5565/6.2898, 2.8472/6.1782, 3.8610/6.0218, 5.7430/5.6148 and 7.3930/5.2953 cm,
which are the printed values 2.56/6.29, 2.85/6.18, 3.86/6.02, 5.74/5.61 and
7.39/5.30. This was verified before release.

The original file names carried a `thr2` tag for the 2 cm arrival threshold used
in the paper, and `tv03` for the 0.03 s filter. They were renamed here so that
the schedule and the filter constant are both visible in the name.
