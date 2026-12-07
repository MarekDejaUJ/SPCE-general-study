# Synthetic permutation tests under selection: protocols, code and results

This repository holds the registered protocols, the simulation code, the results and the application
of the study of synthetic permutation tests for small treated groups under selective assignment. The
procedure is implemented in the Julia package
[SyntheticPermutationTests.jl](https://github.com/MarekDejaUJ/SyntheticPermutationTests.jl).

| Protocol | Content | Package |
|---|---|---|
| `protocols/SPCE_GEN_PLAN_v1.2.md` | registered simulation: matched, differenced and early-baseline comparisons, combined and calibrated rules, difference in differences with randomization inference; theory, robustness, effect and planning grids | 0.3.0 |
| `protocols/SPCE_GEN_PLAN_v1.1.md` | registered simulation of the same panels with the differenced comparison fitted on uncentred outcomes | 0.2.0 development version, commit 2db9e48 |
| `protocols/SPCE_GEN_APP_v1.0.md` | application to the 2014 Medicaid expansion, fixed before any outcome was read | 0.3.0 |

Departures from the protocols are listed in `protocols/DEVIATIONS.md`. Production ran on the Lem and
Ares clusters of the PLGrid infrastructure.

## Contents

```
protocols/                  protocols v1.1, v1.2, application protocol, deviations
code/simulation/            harness.jl, run_cell.jl, summarise.py and reproduce.py of protocol v1.2
code/simulation_v1.1/       harness.jl, run_cell.jl and summarise.py of protocol v1.1
code/application/           prepare_data.R and analysis.jl of the application protocol
code/paper_tables.py        data files, tables and figures of the paper from results/
code/effect_truth.py        mean estimand per effect cell from the row files
results/simulation/         summary_theory.csv, summary_null1.csv, summary_effect1.csv,
                            effect1_truth.csv, planning/ (row files of the planning grid)
results/simulation_v1.1/    summary_theory.csv of protocol v1.1
results/application/        main.csv, yearly.csv, run_info.txt, panel_counts.txt
```

Each `code/*` folder with Julia code has its own `Project.toml` and `Manifest.toml`, which fix every
package version, including the commit of SyntheticPermutationTests.jl. The row files of the simulation
(one line per replication) are archived separately: https://doi.org/10.5281/zenodo.24920707.

## Reproducing the simulation

Julia 1.12 is required. From `code/simulation`:

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. run_cell.jl --grid theory --list
julia --project=. run_cell.jl --grid theory --cell 2 --out runs/theory
python summarise.py runs/theory --out runs/theory/summary.csv
```

Grids: `theory`, `null1`, `effect1`, `planning`, and `null2`, `effect2` of the second stage (protocol
v1.2), and `smoke` (a few small cells for a first test). Options of `run_cell.jl`: `--cell k`, `--cells a:b` or a cell name; `--reps a:b`;
`--chunk 10` (replications per output file); `--part i/P` (process i of P sharing the work);
`--B` (relabellings, 999 in the study). An interrupted run resumes and skips finished files. The
folder `code/simulation_v1.1` works the same way with the grids of protocol v1.1 (`theory`, `null`,
`effect`, `planning`, `smoke`). `reproduce.py` compares the rows of the two protocols on their shared
panels.

Every random number derives from a string that names the protocol stream, the cell and the
replication (`seed64` = first eight bytes of SHA-256, generator Xoshiro), so the results do not depend
on the number of processes or output files. The stream token `f5abf181dfb96162`, the first 16
hexadecimal digits of the SHA-256 of protocol v1.1 as frozen, is written in `harness.jl`; protocol v1.2
reuses it, so both protocols analyse the same panels. Test decisions and p-values reproduce exactly;
estimates and interval limits can differ between processors at the order of 1e-9, because the weight
solver stops at its accuracy certificate.

## Reproducing the application

The panel is the state-level file `ehec_data.dta` of the Mixtape Sessions course on difference in
differences (https://github.com/Mixtape-Sessions/Advanced-DID), derived from the American Community
Survey. The source states no licence, so the file is not included here; `prepare_data.R` downloads it
and stops unless its SHA-256 equals
`449ba2e38df82c935c7ce78883c9a8768a90fb2e016990841fd96cd5e1523419`. R with the packages `haven` and
`digest` is required. From `code/application`:

```
Rscript prepare_data.R .
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. analysis.jl .
```

The seed token `71a8cdb94b12463e` (the first 16 hexadecimal digits of the SHA-256 of the application
protocol as frozen) is written in `analysis.jl`.

## Tables and figures of the paper

```
python code/paper_tables.py paper
```

writes `paper/data`, `paper/tables` and `paper/figures` from `results/` (Python 3 with matplotlib).
The means of the Medicaid panel by group need `code/application/results/panel.csv` from
`prepare_data.R`.

## Results

`summary_*.csv`: one line per cell. `cell` names the block, the serial correlation, the family, the
number of treated units, the ratio of controls to treated units, the number of pre-intervention years,
the assignment, the effect type and the effect size. For each rule (`matched`, `differenced`, `early`,
`combined`, `combined_early`, `calibrated`, `calibrated_early`, `did`): rejection rate `rej_<rule>`
with Monte Carlo standard error `mcse_<rule>`; bias, root mean squared error and coverage of the
estimates and intervals with their standard errors; `evaluable_rate`, `check_fail_rate`, `cap_stops`.
`planning/`: one line per planning panel, rule and effect with the planned rejection rate.
`effect1_truth.csv`: mean over the replications of the estimand of each effect cell.
Application: `main.csv` (estimate, p-value, 95% interval, p-value of the pre-intervention check and
decision per comparison and rule, in percentage points), `yearly.csv` (the same per post-intervention
year), `run_info.txt` (seed, units, certificate, penalties).

## Licence

Code: GPL-3.0-only (`LICENSE`). Protocols and results: CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/). Copyright (C) 2026 Marek Deja.
