# es6p-circadian

Computational screen of how **light, temperature and the circadian clock** regulate phosphorylation of ribosomal protein eS6 (eS6 ⇄ eS6-P). Code is written in Julia.

## 1. Scientific question

eS6 is phosphorylated by a kinase and dephosphorylated by a phosphatase. In experiments, eS6-P oscillates over the day, and the pattern depends on the light regime (constant light or light-dark), the temperature cycle, and whether the clock is functional (WT or CCA1-OE).

**Question:** how must light (L), temperature (T) and the clock (C) act on the kinase and on the phosphatase to reproduce the measured eS6-P patterns in all conditions?

## 2. Model

Two forms of the protein, eS6 and eS6-P, are interconverted:

```
eS6  --kinase (rate)-->  eS6-P  --phosphatase (rate_p)-->  eS6

d[eS6]/dt   = -(kf0 + kf·rate)·[eS6] + (kr0 + kr·rate_p)·[eS6-P]
d[eS6-P]/dt = +(kf0 + kf·rate)·[eS6] - (kr0 + kr·rate_p)·[eS6-P]
```

Light, temperature and the clock are three further state variables that follow the imposed light, temperature and clock signals. They enter through Hill functions (`light_hill`, `temp_hill`; clock level `Iclock`), and their direction of action is fixed:

| Input | Acts on the kinase | Acts on the phosphatase |
|---|---|---|
| Light (L) | activates | inhibits |
| Temperature (T) | inhibits | activates |
| Clock (C) | inhibits | activates |

What is **not** fixed is how the inputs are combined. The screen tests **234 structures**: the kinase rate and the phosphatase rate are each built from L, T and C using only `+` and `*`, for example `L`, `L+T`, `L*T`, `(L+C)*T`. The kinase always contains light. Structure 26 is the benchmark: kinase `L`, phosphatase `(L+C)*T`.

## 3. Experimental conditions (20)

| Factor | Levels |
|---|---|
| Light | Case A = constant light (cLL); Case B = light-dark (LD) |
| Clock | On = WT; Off = CCA1-OE |
| Day/night temperature (°C) | 22/22, 28/8, 22/4, 16/4, 8/28 |

The period is 24 h. Light and the high temperature are on from ZT 0 to 16; ZT 16 to 24 is night. For each condition the experiment gives one of three outcomes: eS6-P peaks in the day (+1), peaks at night (−1), or stays flat (0). These are stored in `Weighted_FoldChange_n.dat`. A simulated fold change below 1.5 counts as flat.

## 4. What the analysis does

1. **Parameter sampling.** For each campaign, 1000 parameter sets are drawn (row 1 = basal values; rows 2–1000 = truncated log-normal draws, seed 20250113).
2. **Screen.** Every structure is simulated with every parameter set under all conditions (about 4.7 million simulations per campaign).
3. **Scoring.** A simulated condition earns credit when its peak phase (day, night or flat) matches the experiment. Amplitude adds up to half of the credit. A parameter set's score is its mean credit. Structures are ranked by the mean number of conditions matched by their 50 best parameter sets.
4. **Trajectories and checks.** The 13 best structures (5 parameter sets each) are simulated again and plotted. The code lists which conditions each one matches.
5. **Sensitivity analysis.** For the best structures, the daily swing of one input (light, temperature or clock) is removed from the kinase or from the phosphatase, and the change in eS6-P fold change is recorded.
6. **Comparison with data.** The best model's eS6-P is plotted against the measured immunoblot values.

The three campaigns differ in how the parameters are varied:

| Campaign | Parameter variation | Ktemp (temperature threshold) | Screen script |
|---|---|---|---|
| `1ktemp` | all parameters up to 2-fold | one value for all conditions | `run_screen_server_1_humpcalc.jl` |
| `1ktemp_10pct` | 2-fold, but Ktemp only ±10 % | one value for all conditions | `run_screen_server_1_humpcalc.jl` |
| `2ktemp_10pct` | 2-fold, but Ktemp ±10 % | Ktemp1 in cLL, Ktemp2 in LD | `run_screen_server_1_humpcalc_2Ktemp.jl` |

## 5. Files

| File | Content |
|---|---|
| `Circadian_eS6P_combined.ipynb` | Main analysis (sampling, ranking, trajectories, checks, sensitivity). Saved without outputs. |
| `Plot_model26_vs_exp.ipynb` | Plots model(s) against the immunoblot data. |
| `combinations.jl` | Definition of the 234 structures. |
| `combinations_registry.csv` | The 234 structures as a table. |
| `run_screen_server_1_humpcalc.jl` | Screen with one Ktemp. |
| `run_screen_server_1_humpcalc_2Ktemp.jl` | Screen with two Ktemp. |
| `eS6Pdata_for_Suchana-08102026.xlsx` | Experimental immunoblot data (sheet "Data summary"). |
| `Weighted_FoldChange_n.dat` | Experimental target per condition: mean fold change, peak phase (+1 / −1 / 0) and the weighted value `phase × (fold change − 1)`. |

## 6. Requirements

Julia 1.11 and Jupyter with the Julia kernel (IJulia). Install the packages once:

```julia
using Pkg
Pkg.add(["CSV","DataFrames","XLSX","Distributions","DifferentialEquations","SciMLBase","Plots","StatsPlots","Measures","CairoMakie","IJulia"])
```

## 7. Settings to change before running

The paths in the files come from the original computer. Change these to your own:

| Where | Setting | Set it to |
|---|---|---|
| Main notebook, **Setup** cell | `PROJECT_DIR` | A folder on your computer. Results are written to `PROJECT_DIR/final_results/`. Put the Excel file in this folder. |
| Main notebook, **Setup** cell | `SRC_DIR` | The folder that contains `combinations.jl`. |
| Main notebook, Step 2 onward | `OLD_ROOT` | The folder(s) that hold the screen output (`combination_screen_summary_ALL.csv`). |
| Each screen script, line 17 | `OUTPUT_FOLDER` | The folder that holds that campaign's `samples.csv` and `combinations_registry.csv`. |
| `Plot_model26_vs_exp.ipynb`, top of cell | `DATA_DIR`, `XLSX_PATH`, `CSV_DIR`, `OUTDIR` | Your folder with the Excel file, and the folder with the trajectories from notebook Step 3. |

For the plot notebook, `CSV_DIR` must be the trajectory folder your own run produced. With the default settings this is `PROJECT_DIR/final_results/2foldchange_2ktemp_10pct/traj_data_20Cond_13Models_5Param`. The notebook as saved points to a folder with `15Models` in its name, because it was made from an earlier run.

## 8. How to run

In the notebooks, each cell is found by the heading above it.

**Step 1: parameter sets.** In `Circadian_eS6P_combined.ipynb`, run in this order:
1. **Setup: packages, paths, conditions, run settings**
2. **Parameter sampling** (Part A)
3. **1c. Parameter sets for the three campaigns**

This writes one `samples.csv` per campaign into `PROJECT_DIR/final_results/<campaign folder>/`. To also write the registry and the experimental targets, run **1d. Structure registry**, and then the Part A cell **Experimental targets** followed by **1b**.

**Step 2: screen.** Do this in a terminal, once per campaign:
1. Put that campaign's `samples.csv` and `combinations_registry.csv` into one folder.
2. Set `OUTPUT_FOLDER` in the script to that folder.
3. Run:

```
julia --threads auto run_screen_server_1_humpcalc.jl          # 1ktemp and 1ktemp_10pct
julia --threads auto run_screen_server_1_humpcalc_2Ktemp.jl   # 2ktemp_10pct
```

It writes `combination_screen_summary_ALL.csv` and `hump_8x28_all.csv` (size of an unwanted night peak of eS6-P in the 8/28 cycle). Use a machine with several cores.

**Step 3: analysis.** Back in the main notebook, run the steps in order:

| Notebook step | Cells | Result |
|---|---|---|
| 2 Rankings | 2a–2e | Scores and ranks all structures on 10, 16 and 20 conditions; ranking plots and heatmap |
| 3 Trajectories | 3a–3c | Time courses of the 13 best structures |
| 4 Checks | 4a | Conditions matched by each plotted parameter set |
| 5 Sensitivity | 5a–5c | 5a runs the simulations with one input frozen; 5b plots; 5c prints the tables |

**Step 4: comparison with data.** Open `Plot_model26_vs_exp.ipynb`:
- Cell 1 plots one structure (`COMBO`, default 26): its best parameter set (lowest RMSE) against the data, one figure per light condition.
- Cell 2 ranks all structures in the trajectory file by RMSE, saves `model_ranking.csv`, and plots the top structures.

## 9. Messages you may see (they are not errors)

When you run the notebook, you may see two messages that look like problems. You can safely ignore them.

**"MISSING" next to `run_screen.jl` and `run_screen_humpcalc.jl`**
This appears in the "Check paths" cell. The notebook is looking for the screen scripts under their old names. In this repository the same scripts have longer names (`run_screen_server_1_humpcalc.jl` and `run_screen_server_1_humpcalc_2Ktemp.jl`). The scripts are here. The notebook just doesn't recognise the new names, and nothing stops running.

**"Screen output missing"**
This appears in cell 1e. The notebook is looking for the results file `combination_screen_summary_ALL.csv`. That file only exists after you have run the screen (Step 2). Before that, this message is normal. It goes away once the screen has finished.

## 10. Glossary

| Term | Meaning |
|---|---|
| cLL / LD | Constant light / light-dark cycle |
| WT / CCA1-OE | Wild type with a clock / CCA1-overexpressing line without a functional clock |
| ZT | Zeitgeber time: hours since lights on (ZT 0) |
| 22/4 | 22 °C by day and 4 °C by night (same notation for the other temperature pairs) |
| Structure / model | One of the 234 ways of combining L, T and C in the kinase and phosphatase rates |
| Fold change | Peak divided by trough of eS6-P over one cycle |
| RMSE | Root-mean-square error between simulated and measured eS6-P |
