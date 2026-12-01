# results/

Run-level results that back the tables of the paper. These files let a reader
verify every reported number without re-running the optimizers, which takes
several hours per scenario.

## Contents

```
scenI/   Validation_Results_rev.mat     4 packages,  grid 13x14
scenII/  Validation_Results_rev.mat     6 packages,  grid 13x14
scenIII/ Validation_Results_rev.mat     8 packages,  grid 14x15
scenIV/  Validation_Results_rev.mat    10 packages,  grid 15x16
expA/    EksperimenA_Results.mat, Summary_ExpA.csv, Raw_ExpA.csv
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

All of them were checked against the MAT file of the same folder. See
`docs/PROVENANCE.md`.

## Still to be added

- `expPSOCG/`: `EksperimenPSOCG_Results.mat`, `Summary_PSOCG.csv`, `Raw_PSOCG.csv`
- `noise/`: the exports of `run/modul_rev_4w_10pack_FSTC_noise.m`
