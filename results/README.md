# results/

Run-level results that back the tables of the paper. These files let a reader
verify every reported number without re-running the optimizers, which takes
several hours per scenario.

## Contents

```
scenI/    Validation_Results_rev.mat     4 packages,  grid 13x14
scenII/   Validation_Results_rev.mat     6 packages,  grid 13x14
scenIII/  Validation_Results_rev.mat     8 packages,  grid 14x15
scenIV/   Validation_Results_rev.mat    10 packages,  grid 15x16
scenI-IV/Poin1/                          safety analyses, see below
expA/     EksperimenA_Results.mat, Summary_ExpA.csv, Raw_ExpA.csv
expPSOCG/ EksperimenPSOCG_Results.mat, Summary_PSOCG.csv, Paired_PSOCG.csv, Raw_PSOCG.csv
nfe/      NFE_per_run.csv, NFE_summary.csv
noise/    four noise_FSTC_scenIV_GWOCG_*_results.mat, README.md
```

Every `Validation_Results_rev.mat` carries its own identity, so the four files
can always be told apart even when they are moved out of their folders:

```matlab
S = load('Validation_Results_rev.mat');
S.scen        % 'scenI' | 'scenII' | 'scenIII' | 'scenIV'
S.hasil.n     % 4 | 6 | 8 | 10
S.cg          % conflict-graph size and pair reduction
```

| Folder | `scen` | `n` | Candidate pairs \|E\|/M | R_pair |
|---|---|---|---|---|
| `scenI/` | scenI | 4 | 6 / 6 | 0.00 % |
| `scenII/` | scenII | 6 | 14 / 15 | 6.67 % |
| `scenIII/` | scenIII | 8 | 16 / 28 | 42.86 % |
| `scenIV/` | scenIV | 10 | 28 / 45 | 37.78 % |

## A note on the scenario coordinates

`pilihSkenario` in `run/validasi_statistik_rev.m` stores the inbound and
outbound **stations**, which lie one cell outside the grid (`x = 0`, `y = 0`,
`x = nx+1` or `y = ny+1`). Table 7 of the paper lists the inbound and outbound
**cells**, that is the first and the last cell of each path inside the grid.
The two therefore differ by one cell at the entering and at the leaving end:
station `[0 7]` is cell `(1,7)`, and station `[14 12]` on the 13x14 grid of
Scenario I is cell `(13,12)`. The paths themselves, in `hasil.pathX` and
`hasil.pathY`, run between the cells and not between the stations.

## What each file holds

`Validation_Results_rev.mat` is written by `run/validasi_statistik_rev.m` and
contains the scenario (`hasil`, including the Q-learning paths), the protocol
settings, the timing of every repetition (`cpuAll`), the reported median per
run (`cpuMatrix`), the execution order (`orderAll`), **the final schedule of
every run of every method** (`infoAll`), the verification outcomes, and the
summary tables. `infoAll` is what lets the safety and FSTC analyses run without
re-optimizing.

## Why both MAT and CSV

The MAT file is the complete record and is what the analysis scripts read. The
CSV files are the only MATLAB-free route to the analysed numbers: the tables
inside the MAT file are MATLAB `table` objects, which other languages cannot
read. See `docs/PROVENANCE.md`.

## Files per scenario

| File | Content | Table in the paper |
|---|---|---|
| `Validation_Results_rev.mat` | complete record, including the schedule of every run | all |
| `Raw_All_Runs.csv` | one row per run and method, 450 rows | the basis of everything below |
| `Summary.csv` | aggregate per method | 8, 9, 10, 12 |
| `Paired_CPU_vs_GWOCG.csv` | paired computation-time differences | 11 |
| `Paired_Makespan_vs_GWOCG.csv` | paired makespan differences | 11 |
| `Ablation_CPU.csv` | A/A, residual implementation, pure pruning, total | 13 |
| `Order_Effect.csv` | execution-order audit | protocol check |

## Poin1/ : the safety analyses

`Poin1/` sits inside each scenario folder and holds the output of the three
safety scripts. All three write to `fullfile(fileparts(resultFile),'Poin1')`,
so they land next to the `Validation_Results_rev.mat` they were run on.

| File | Written by | Content | Table in the paper |
|---|---|---|---|
| `A_Footprints.csv` | `analisis_keselamatan_poin1.m` | footprint and margin per package | inputs of 15 |
| `B_SamplingLemma.csv` | same | sampling-lemma slack per package pair | S5.1, slack row of 15 |
| `C_ContinuousVsDiscrete.csv` | same | sampled versus exact continuous-time check, per method | S5.2, exact rows of 15 |
| `D_ResamplingDeviation.csv` | same | deviation introduced by path resampling | 15 |
| `E_SafetyBudget_GWOCG.csv` | same | safety budget of Eq. (35) | 15 |
| `F_FSTC_Actual.csv` | same | closed-loop FSTC per run | FSTC rows of 15, and Fig. 25 |
| `G_GammaSweep.csv`, `GammaSweep_Raw.csv` | same, part G | safety-factor sweep, reference model | 16, columns 1-6 |
| `H_FSTC_Gamma_Summary_scenIV.csv`, `H_FSTC_Gamma_Raw_scenIV.csv` | `cek_FSTC_gamma.m` | safety-factor sweep, closed loop | 16, columns 7-8 |
| `H_InboundHold_Ref.csv` | `analisis_keselamatan_inbound.m` | departure-side clearance, reference model | S5.3 |
| `I_InboundHold_FSTC.csv` | same | departure-side clearance, closed loop | S5.3 |

The safety-factor sweep is run on Scenario IV only, so the `G_` and `H_FSTC_Gamma_`
files exist in `scenIV/Poin1/` alone. `cek_FSTC_gamma.m` sweeps
`gamma = 0, 0.05, 0.10`, which is why the closed-loop columns of Table 16 are
empty for `gamma >= 0.15`.

Each of these is produced by its script from the `Validation_Results_rev.mat`
of the same folder, so it carries the schedules of that file. The provenance of
the MAT files and of the other CSV exports is recorded in `docs/PROVENANCE.md`.
