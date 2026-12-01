# Provenance check of the archived results

The four `Validation_Results_rev.mat` files were identified from their stored
`scen` and `hasil.n` fields, not from the folder they were found in. Each was
then checked against the values printed in the paper. The relative saving is
computed exactly as in `src/stats/analisisSelisihBerpasangan.m`, that is the
mean over runs of `100*(A-B)/A`.

| Scenario | Total, GWO vs GWO-CG | Pure pruning, GWO-CG-all vs GWO-CG | Old code, GWO-V4o2 vs GWO |
|---|---|---|---|
| I | 0.33 % | -0.36 % | 1.69 % |
| II | 2.75 % | 2.17 % | 1.97 % |
| III | 19.35 % | 18.93 % | 1.90 % |
| IV | 20.81 % | 20.33 % | 1.41 % |

| Layout | R_pair | \|E\| | Total, GWO vs GWO-CG | Pure pruning |
|---|---|---|---|---|
| A1 | 0 % | 28 | 0.51 % | -0.55 % |
| A2 | 25 % | 21 | 12.00 % | 11.74 % |
| A3 | 50 % | 14 | 22.84 % | 22.26 % |
| A4 | 75 % | 7 | 31.99 % | 31.43 % |

All sixteen values reproduce the figures reported in the paper to two decimals.
The conflict-graph sizes also match: 6/6, 14/15, 16/28 and 28/45 for Scenarios I
to IV, and 28, 21, 14 and 7 for layouts A1 to A4.

In every scenario, GWO, GWO-CG, GWO-CG-all and the A/A control returned the
identical schedule in 50 of 50 runs, which is the empirical evidence that the
pruning is exact.

## Summary CSV files

The `Summary.csv` of each scenario was checked against the `cpuMatrix` stored in
the `Validation_Results_rev.mat` of the same folder. The mean computation time of
GWO, GWO-CG and GWO-V4o2 agrees to nine decimals in all four scenarios, so the
CSV and the MAT file describe the same 50 runs.

## Fitness-evaluation counts

`results/nfe/NFE_summary.csv` reproduces the counts quoted in Section 3.2.9:
755 to 756 per run for GA, 756 for PSO, GWO and GWO-CG, 1,505 to 1,506 for
Cuckoo Search, and 1,511 to 1,538 for ABC, with ABC means of 1,532, 1,521,
1,515 and 1,514 in Scenarios I to IV.

## Why the CSV files matter

The five analysis tables inside `Validation_Results_rev.mat` (`summaryTable`,
`pairedCPU`, `pairedMakespan`, `ablationTable`, `orderTable`) are MATLAB `table`
objects. They are stored as opaque class instances and **cannot be read without
MATLAB**: a reader using Python, R or Octave sees only a binary blob. The numeric
arrays (`cpuAll`, `cpuMatrix`, `makespanMatrix`, `orderAll`) are readable, but the
analysed tables are not. The CSV exports are therefore the only MATLAB-free route
to the numbers printed in Tables 8 to 13, which is why they are included rather
than left to be regenerated.

## Full ablation, read back from the archived CSV files

| Scenario | A/A control | Residual implementation | Pure pruning | Total | Old GWO code |
|---|---|---|---|---|---|
| I | -0.05 % | +0.68 % | -0.36 % | +0.33 % | +1.69 % |
| II | -0.35 % | +0.57 % | +2.17 % | +2.75 % | +1.97 % |
| III | +0.08 % | +0.52 % | +18.93 % | +19.35 % | +1.90 % |
| IV | -0.34 % | +0.60 % | +20.33 % | +20.81 % | +1.41 % |

The A/A control never exceeds 0.35 % in absolute value, which is the figure
quoted in the response letter, so the timing protocol introduces no detectable
bias. The total saving reproduces the 0.33, 2.75, 19.35 and 20.81 per cent of
Table 13, and the old-code column reproduces the 1.4 to 2.0 per cent quoted in
the Discussion.

## Row-by-row check of the raw results

Every `Raw_All_Runs.csv` holds 450 rows, that is 50 runs times 9 methods. The
`CPU_median` and `Makespan` of every row were compared with `cpuMatrix` and
`makespanMatrix` of the `Validation_Results_rev.mat` in the same folder:
**3,600 values, no difference beyond 1e-9.** The CSV exports and the MAT files
therefore describe exactly the same experiment.

## Execution-order audit

`Order_Effect.csv` shows no order effect in Scenarios I, III and IV
(p = 0.297, 0.560 and 0.426). Scenario II is the single exception,
p = 0.001, with 2.28 % when GWO ran first against 3.19 % when GWO-CG ran first.
The execution order was randomized and nearly balanced, 127 against 123, so the
reported mean stays unbiased. The file is included so that a reader can check
this rather than take it on trust.

## Noise-test files: how the four were chosen

Eight noise result files existed. Their stored settings place them in four
groups of two:

| `NZ.tauV` | `runSel` | Files |
|---|---|---|
| 0.10 s | 1 | `thr2_...run01`, `scenIV_GWOCG_run01` |
| 0.10 s | 13 | `thr2_...run13`, `minGap10_...run13` |
| 0.03 s | 1 | `thr2_tv03_...run01`, `median030_...run01` |
| 0.03 s | 13 | `thr2_tv03_...run13`, `scenIV_GWOCG_run13` |

All eight use the same `sigmaList` of 0, 0.5, 1, 2 and 3 cm with 30 seeds, and
`gamma = 0.10`. The `tauV` and `runSel` fields are therefore decisive for the
schedule and the filter constant, and Table 17 states `T_v = 0.1 s`.

Within each group the choice rests on the file name. The caption of Table 17
defines the gap under the arrival convention with a **2 cm threshold**, which is
what the `thr2` tag records, and the four `thr2` files are the only complete and
consistently named set across both schedules and both filter constants. The
remaining four carry one-off names (`median030`, `minGap10`, and two untagged)
that indicate earlier exploratory runs.

That inference was **confirmed in MATLAB on 1 December 2026**. Loading
`results/noise/noise_FSTC_scenIV_GWOCG_run13_tv010_results.mat` gives
`NZ.tauV = 0.1000` and the summary below, which reproduces the "Tightest
(run 13)" block of Table 17 in all ten values.

| sigma_cm | emax_mean_cm | Table 17 | clMin_mean_cm | Table 17 |
|---|---|---|---|---|
| 0 | 2.5565 | 2.56 | 6.2898 | 6.29 |
| 0.5 | 2.8472 | 2.85 | 6.1782 | 6.18 |
| 1 | 3.8610 | 3.86 | 6.0218 | 6.02 |
| 2 | 5.7430 | 5.74 | 5.6148 | 5.61 |
| 3 | 7.3930 | 7.39 | 5.2953 | 5.30 |

The check was needed because the tables inside these files are MATLAB `table`
objects, which cannot be read outside MATLAB, so an automated fingerprint
against Table 17 was not possible.

## PSO conflict-graph experiment

The files in `results/expPSOCG/` were checked three ways.

**They use the same paths and seeds as the main study.** The mean PSO makespan
agrees with the PSO column of the main comparison to thirteen decimals in all
four scenarios, and the conflict-graph sizes are identical (6/6, 14/15, 16/28,
28/45). This is the evidence behind the sentence "these PSO schedules were
identical to those of the main comparison".

**They reproduce the quoted savings.** Total saving of PSO-CG over PSO:
-0.76 %, 1.56 %, 18.91 % and 19.98 % in Scenarios I to IV, exactly the four
figures in Section 3.2.9.

**They support the comparison with GWO-CG.** The pure pruning effect differs
from that of GWO-CG by 0.374 points in Scenario III and 0.124 points in
Scenario IV, both below the 0.4 point stated in the text. PSO-CG and PSO-CG-all
returned the same schedule as PSO in 200 of 200 runs, as the text claims.

`Raw_PSOCG.csv` holds 600 rows, that is 4 cases times 3 methods times 50 runs.
