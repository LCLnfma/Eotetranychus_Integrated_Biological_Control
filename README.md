# Integrated biological control of Eotetranychus sp. in peach

Code and simulation results for the manuscript "Timing and compatibility shape integrated biological control of Eotetranychus sp. in peach: Modeling Beauveria bassiana and Neoseiulus californicus".

## Repository structure

- `data/`: required input datasets (add the three original input CSV files; they are not included in this package).
- `scripts/`: MATLAB scripts for the individual controls, 84 integrated scenarios, Pareto analysis, heat map, and temporal trajectories.
- `results/`: numerical results from the final simulations, PRCC analysis, and decision-weight sensitivity analysis.
- `figures/`: destination for exported figures.

## Input data

Place the following original files in `data/` without changing their column names:

| File | Content | Required columns |
|---|---|---|
| `E_kankitus.csv` | Field observations of mobile Eotetranychus sp. mites per leaf | `Fechas`, `Promedio` |
| `temperatura_tepe.csv` | Daily mean temperature | `Fecha`, `Temperatura` |
| `posterior_Global_with_p.csv` | Posterior samples from the previously calibrated pooled population model | `a_beta`, `b_beta`, `k_beta`, `c2`, `a2` |

The original input filenames and CSV headers are retained to preserve compatibility with existing datasets. The historical filename E_kankitus.csv refers to the population described as Eotetranychus sp. in the present manuscript.

## Running the MATLAB scripts

1. Run `scripts/integrated_control_84_scenarios.m` with `RUN_SECTION31 = true` to reproduce the individual control results and the `only_control.pdf` figure (Section 3.1).
2. To reproduce all 84 integrated control scenarios, set `RUN_SECTION31 = false` and keep `RUN_FULL_GRID = true`. This computation may take several hours.
3. Run `scripts/temporal_trajectories.m` to generate the heat map and temporal figures for the selected strategies. The script reads the three prepared CSV files in `results/` and does not repeat the 84-scenario analysis. Both scripts use up to 500 posterior samples with random seed 1.

The scripts automatically write their outputs to `results/` and `figures/`. Preserve the directory structure when running them.

## Schedule identifiers

- `Early_5d`: early intervention, two fungal applications 5 days apart.
- `Early_7d`: early intervention, two fungal applications 7 days apart.
- `Late_5d`: late intervention, two fungal applications 5 days apart.
- `Late_7d`: late intervention, two fungal applications 7 days apart.

The release parameters used are K_S = 2040.9, C_S0 = 0.458186, and r_S = 0.508528 per day.

## Result files

- `summary_section31_individual_controls.csv`: five reference and individual-control treatments.
- `summary_integrated_sachets.csv`: all 84 integrated scenarios.
- `pareto_early_sachets.csv`, `pareto_late_sachets.csv`: nondominated strategies (28 early and 24 late).
- `summary_integrated_sachets_ranked.csv`, `top10_AUC_sachets.csv`, `top10_peak_sachets.csv`: supplementary rankings.
- `PRCC_early.csv`, `PRCC_late.csv`: coefficients and p-values for the 17 parameters and four response variables.
- `PRCC_parameter_ranges.csv`: baseline values and LHS sampling bounds.
- `PRCC_samples_early.csv`, `PRCC_samples_late.csv`: 1,000 sampled parameter combinations and responses per strategy.
- `simplex_grid_early.csv`, `simplex_grid_late.csv`: strategy selections for 4,851 weight combinations per timing group.
- `simplex_frequency_early.csv`, `simplex_frequency_late.csv`: selection frequencies by Pareto strategy.

## Additional scripts to add

The separately maintained logistic-fit, LHS–PRCC and simplex-weight scripts are not included in this package. Add their final versions to `scripts/` and align their input/output paths with this structure. In particular, the simplex script should read `results/pareto_early_sachets.csv` and `results/pareto_late_sachets.csv`. The PRCC script should write `PRCC_parameter_ranges.csv` and `PRCC_samples_early.csv` / `PRCC_samples_late.csv` rather than the former Spanish filenames.

## Software

MATLAB. The integrated-control and temporal scripts use the `ode15s` solver and posterior quantiles; the separate logistic-fit script uses Optimization Toolbox (`lsqcurvefit`) and the PRCC script uses Statistics and Machine Learning Toolbox. Use the MATLAB release available for your original simulations.

## Package preparation

The two scripts were translated and made portable without intentionally modifying their numerical calculations. CSV contents are unchanged except for translation of the four schedule identifiers. The result datasets were checked for their expected dimensions and matching schedule identifiers. The scripts have not been executed in MATLAB during this preparation. The original raw input datasets and the final versions of the remaining three scripts must be added before publication.
