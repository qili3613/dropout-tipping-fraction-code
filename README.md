# Code for "What share of dropouts would overturn a survival benefit? Sharp bounds and a tipping fraction for restricted mean survival time"

This package holds the R code and the stored results behind the article and its supplement. The code files hold no explanations, so everything is explained here.

## Contents

| Folder | What it holds |
|---|---|
| `R/` | `bounds.R` is the method. `designs.R` has the simulated designs. `udca_data.R` prepares the first example |
| `scripts/` | One script for each set of results, see below |
| `results/` | The stored results. `results/tables/` has every table of the article and the supplement |
| `figure/` | Figure 1. `scripts/figure.wl` makes the PDF file with Wolfram. The PNG file is made from it at 600 dpi |
| `tests/` | Checks of the code, see below |

## Data

No data file is included. Both data sets come with the R package `survival`, as `udca` and `rhDNase`.

## Using the method on another trial

```
source("R/bounds.R")
x <- arm(steps(time1, status1, 1, 1460), 1:1460)
y <- arm(steps(time0, status0, 1, 1460), 1:1460)
ends(x, y, c(0, 0.25, 0.5, 1))
tipping(x, y)
guarded(x, y)
```

`x` is the experimental arm and `y` the control arm. `time` is in days and `status` is 1 for an event, 2 for a withdrawal and 0 for administrative closure. Here the grid has steps of 1 day and the horizon is 1,460 days. A larger effect must be better, so the event has to be a bad one.

| Function | Result |
|---|---|
| `ends` | The bounds of the effect at each fraction, with standard errors. Fraction 0 is the usual difference in restricted mean survival time |
| `tipping` | The estimated tipping fraction and its lower limit. `Inf` means that there is no tipping point. `single` is the limit with the best sample price only |
| `guarded` | The limit with 1 added patient per arm (`limit`), the lower limit of the worst case with these patients (`at_one`) and the steps at which the added event was worst. The event is tried at every step before the horizon. With daily steps over 4 years this takes a few seconds to about 2 minutes |
| `needed` | The fraction that corresponds to a hazard ratio after withdrawal (Theorem 4) |

## How to run

The versions used are in `versions.txt`. Run everything from the main folder, for example `Rscript scripts/udca_tables.R`. The simulations use up to 4 cores through forking, which does not work on Windows. `bash run_all.sh` makes all results again and then the tables. The simulations take most of the time. To get only the tables from the stored results, run `python3 scripts/tables.py`, which takes a few seconds. Figure 1 needs `wolframscript`, the font Times New Roman and `pdftoppm` from Poppler. Without `wolframscript`, `run_all.sh` keeps the stored figure.

| Script | Makes | Used in | Random seed |
|---|---|---|---|
| `udca_tables.R` | `udca.csv`, `udca_rules.csv`, `udca_grid.csv`, `udca_ratio.csv` | Table 1, Tables S5 to S7 | none |
| `earlier_closure.R` | `udca_closure.csv`, `udca_closure_days.csv` | Table S6, Section 6.2, Supplement S4 | none |
| `missing_patients.R` | `udca_missing.csv` | Table S6, Section 6.2 | none |
| `figure_data.R`, `figure.wl` | `curve.csv`, `draws.csv` | Figure 1 | 31 |
| `hazard_ratios.R` | `ratios.csv` | Section 6.2 | none |
| `entry_period.R` | `drift.csv` | Supplement S4 | none |
| `random_selection.R` | `landmark.csv` | Table S8 | 9 |
| `chosen_by_prognosis.R` | `selected.csv` | Table S8 | none |
| `dornase_tables.R` | `dnase.csv` | Section 7, Table S9 | none |
| `main_simulation.R` | `simulation.csv` | Tables 2 and 3, Table S2 | 11 to 15 |
| `average_timing.R` | `average.csv` | Table 2, Table S1 | 505 |
| `small_trials.R` | `small.csv` | Table S3 | 606 |
| `exact_times.R` | `fine.csv` | Table S4 | 71 to 74 |
| `harder_cases.R` | `tail.csv`, `stress.csv` | Tables S10 and S11 | 808 |
| `harder_cases_added.R` | `tail_added.csv` | Table S10 | none |
| `exact_example.R` | `exact_example.csv` | Supplement S3.2 | none |
| `rare_early_events.R` | `rare.csv` | Table S12 | 212 |
| `like_first_example.R` | `like_example.csv` | Table S13 | 313 |
| `rare_after_loss.R` | `closure.csv` | Table S14 | 414 |
| `rare_early_withdrawals.R` | `rare_withdrawal.csv` | Table S15 | 515 |
| `near_one.R` | `near_one.csv` | Supplement S3.2 | 303 |
| `best_price_error.R` | `kink.csv` | Supplement S3.3 | 4 |
| `tables.py` | `results/tables/` | All tables | none |

`main_simulation.R` takes the number of trials, the seed, the output file and the name of the design. `exact_times.R` takes the number of trials, the seed, the name of the design and the output file. `run_all.sh` shows the calls. In `exact_times.R` the added event is placed at the first step only, because trying every daily step would take too long. The random numbers depend on the number of cores set in each script, so it has to stay as it is for the same results.

## Tests

| Test | What it checks |
|---|---|
| `check.R` | The derivatives against numerical differences, the variance at other prices, and the exact search against a dense evaluation of the limit |
| `missing_patients.R` | The bounds and limits with the 10 missing patients against a second calculation that does not use `R/bounds.R`. It works on the times in days, takes the variance from the influence of each patient, and looks for the limit on a grid of fractions |
| `random_laws.R` and `linear_program.py` | The bounds against a linear program over full event-time distributions in 300 random configurations |

## License

MIT, see `LICENSE`.
