# intervention-attribution

Code and data companion for the manuscript **"Exact response tables reveal
high-order interactions in time-resolved ozone control"** (Yi Le and Bo Zhu).

Sector-level ozone control is posed as a **finite cooperative game**. Players
are (precursor sector x 3-h time-window) binary emission switches, the value
function is the MDA8 change of a KPP-compiled CB05 box model, and the object of
study is the full **Möbius (Harsanyi dividend) interaction spectrum**. Exhaustive
enumeration of all 2^16 coalitions in four n = 16 games — two idealized synthetic
scenarios (`r_sat`, `r_lim1`) and two observation-anchored city slices (Dallas
2016 winter, Deer Park 2017 summer) — provides the exact reference against which
low-order truncation, local derivatives (T1/T2, the DDM-1/HDDM-2 equivalents) and
greedy budget allocation are judged.

What this repository does **not** claim: sampling recovery of the spectrum from
fewer than 2^n runs (the spectrum comes from enumeration only), a new sampler, or
a host beyond the 0-D box.

## Repository layout

| path | what it is |
|---|---|
| `_kppwork/` | experiment engine: KPP/CB05 build, box-model driver, campaign sweeps, exact oracle tables, diagnostics and figure drivers |
| `figs/` | the nine manuscript figures, as 400 dpi PNG and vector PDF |
| `met_*.csv` | hourly meteorology per city-season (Open-Meteo): T2m, RH, pressure, wind, shortwave, boundary-layer height |
| `obs_*_cb05.csv` | observation composites routed to CB05 species (PAMS speciated VOC + NOx/O3) per city-season |
| `results_*.txt` | one file per reported diagnostic, written by the scripts below |
| `_kppwork/scratch/` | one-off probe scripts, screenshots and scratch dumps moved out of the pipeline tree in the 2026-12 tidy; kept on disk for provenance, not part of the released pipeline |
| `_archive/` | superseded material (5e18-era diagnostics, template downloads, annotated drafts); not used by any current result |
| `_*`-prefixed files | scratch probes and one-off diagnostics; not part of the pipeline |

## Exact tables included

| file | content |
|---|---|
| `_kppwork/n16_vh_r_sat_m8.csv`, `..._r_lim1_m8.csv`, `..._dallas_2016w_m8.csv`, `..._deerpark_2017s_m8.csv` | the four n = 16 MDA8 oracles: 65,536 rows each, one row per coalition. Columns `name` (mask `m00000`–`m65535`; bits 0–7 = NOx windows 00–03 … 21–24, bits 8–15 = VOC windows), `v_ppb` (daily-mean surface O3, ppb) and `v_mda8` (MDA8, ppb), both absolute — game values are obtained by subtracting the all-on row `m00000` — plus `nfail`, `rc` |
| `_kppwork/co_v_m8_*.csv` | n = 12 (NOx, VOC, CO at 6-h resolution) MDA8 shards behind the n = 12 interaction spectrum |
| `_kppwork/co_vh_m8_*.csv` | the same n = 12 game at 3-h resolution, hourly MDA8 shards behind the spectral ladder figure |
| `_kppwork/n16_vh_*.csv`, `co_vh_m8_*.csv` | the released n = 16 and n = 12 hourly oracles; the n = 8 game of the ladder is the 6-h sub-lattice of `n16_vh_*` (paired 3-h windows). The superseded 5e18 `n16_v_*` / `co_v_m8_*` / `co_v.csv` / `mobius_v_dummy.csv` tables were removed from the repository |
| `_kppwork/hddm_h_v_*.csv` | 512 central-difference runs per city slice (16 players × {1±δ}, plus 120 pairs × 4 corners, δ = 0.05), hourly MDA8 |
| `_kppwork/hddm_h_base_*.csv`, `_kppwork/hddm_h_single_*.csv` | re-runs of the all-on state and the 32 single-window cases with the production d3 metric (mean of hourly means h48–h71). The first campaign pass stored `v_ppb` as the mean of all 5-min rows with t ≥ 48 h, a 0.015–0.020 ppb offset that contaminated the diagonal second difference; the cross terms are unaffected because a constant offset cancels |
| `_kppwork/ekma_grids.npz` | exact KPP/CB05 hourly-MDA8 EKMA ozone isopleth grids for the synthetic, Dallas winter, and Deer Park summer settings |
| `results_three_kernels_players.csv` | Shapley / time-first Owen / species-first Owen per player, four games |
| `results_optimal_plan.csv`, `results_optimal_trunc.csv` | exact budget-constrained optimum and order-q truncated selection per game and budget pair |

## Pipeline in one page

```
observations                anchoring                 campaigns                 analyses
-------------               ---------                 ---------                 --------
AQS/PAMS (_aqs_*.py)        _fit_anchor.py            _gen16_city.py            _errv_full.py
  -> obs_*_cb05.csv    --->  -> results_fit_*.txt ---> _gen_hddm_city.py   --->  _city_spectrum.py
Open-Meteo (_met_pull.py)   _scan_anchor.py             + sweep_hm.sh            _city_trunc.py
  -> met_*.csv              _diag_fit.py                (kpp7, 8 x 3h)           _optimal_plan.py
                                                                                _fig_*.py
```

Every campaign follows the same pattern: a `gen_*.py` writes one namelist per
coalition (switch-off is exact: window emission multipliers 1 → 0, applied on all
three simulated days), a `sweep_*.sh` runs the namelists on sharded KPP build
directories with crash-resume (the ledger is rebuilt from the output table, so an
interrupted sweep continues where it stopped), and an analysis script reads the
merged table. `sweep_hm.sh` drives the shipped 8 × 3h / 24-player hourly campaigns
(`n16_vh_*`), `sweep_co_hm.sh` the CO third-sector campaigns (`co_vh_m8_*`); the
older 6-h runners `sweep_n16.sh` and `sweep_co_m8.sh` are legacy; their
superseded 5e18 `n16_v_*` and `co_v_m8_*` tables were removed from the
repository. The currency of all
comparisons is **distinct coalition evaluations** (= chemistry
runs).

## Model settings of the released tables

All four `n16_vh_*` oracles and the `hddm_h_v_*` Taylor sets were produced with:

- **Water vapour**: `C_H2O = 5.0e17` molecule cm^-3 (2.0% by volume, ~65% RH at 25 C; 44-87% RH across Deer Park summer) for the synthetic games and `deerpark_2017s`. For winter `dallas_2016w`, a fixed 2.0% mixing ratio would exceed saturation below ~17.5 C, so the released Dallas table and HDDM set prescribe the observed 14-day mean relative humidity (`RH_H2O = 70.845%`) via the Buck saturation vapour pressure at model temperature. Water vapour enters the mechanism as an active reactant (O(1D)+H2O, N2O5 hydrolysis, HONO, HO2+HO2+H2O). The earlier 5.0e18 default (20.4% by volume) is superseded.
- **VOC speciation** PAR 55% / TOL 25% / XYL 20% and **no primary PNA emission**
  (`E_PNA = 0`); PNA is formed inside the mechanism only. The superseded
  `cb05d_Main.f90` (50/25/20/5) is kept for history and is not a production source.
- **CO emission** follows the same bimodal traffic profile as NOx and VOC.
- **Windows** 8 x 3 h per sector (n = 16 for NOx + VOC, n = 24 with CO); hourly
  mean output h40-h71 gives the 24 rolling 8-h windows and the 24-h mean.
- **Anchor knobs** (`build_kppa.sh`, `/root/kppa`): PHOT_SCALE, PAR/TOL/XYL/ISOP
  emission factors and PAR/TOL/XYL emission and background fractions on the namelist.

## Script map

### Model, generation and campaigns (`_kppwork/`)

| script | role |
|---|---|
| `kpp_box.py` | box-model driver: config dict → namelist → KPP run → trajectory; scenario defaults, switch mechanics, MDA8 / d3_mean metric |
| `build_kpp7.sh`, `build_kpp6.sh`, `build_kppa.sh` | build `/root/kpp7` (8 x 3h, n = 16/24), `/root/kpp6` (4 x 6h CO backend) and `/root/kppa` (anchor knobs); each runs a gate |
| `cb05_Main_kpp7.f90`, `cb05_Main_kpp6.f90`, `cb05_Main_kppa.f90` | production drivers (PAR 55 / TOL 25 / XYL 20, no primary PNA, C_H2O = 5e17); `cb05d_Main.f90` / `cb05s_Main.f90` are legacy |
| `cb05.kpp`, `cb05_sorg_aq.spc`, `cb05_sorg_aq.def`, `cb05_sorg_aq.eqn` | CB05 mechanism |
| `gen_n16.py`, `gen_co_sweep.py` | namelist generators for the synthetic n = 16 and n = 12 (CO) campaigns |
| `_gen16_city.py`, `_gen_hddm_city.py` | city-anchored n = 16 namelists and Taylor coefficients (8-knob anchored base) |
| `_hourly_tables.py`, `_hourly_core.py`, `_hourly_summary.py` | hourly tables and the `n16_vh_*_m8.csv` oracles written from them |
| `_make_co12_h.py`, `_n12_hourly.py`, `_make_tau2300.py` | n = 12 hourly shards; nocturnal-sink sensitivity build |
| `sweep_hm.sh`, `sweep_co_hm.sh`, `sweep_hddm_city_h.sh`, `sweep_n16.sh`, `sweep_co_m8.sh` | parallel campaign runners (hourly production first, 6-h legacy last) |

### Spectral and truncation diagnostics

| script | role |
|---|---|
| `_errv_full.py` | order mass M(k)/M(1), cumulative share R_q, response-level truncation err_v(q) on the exact n = 16 tables, both metrics |
| `_city_spectrum.py`, `_city_trunc.py` | city-slice spectra and attribution-level trunc(q) |
| `_n16_spectrum.py`, `_m8_spectrum.py` | Möbius spectrum / order masses for the synthetic games |
| `_aw_complete.py`, `_aw_periods.py`, `_aw_spectrum.py`, `_aw_rank_check.py`, `_aw_tablecheck.py`, `_aw_trunc_max.py` | rolling 8-h mean A_w diagnostics behind the SI tables (additivity of the 24 windows, period sums, ranks) |
| `_spec_stats.py` | PR, N50/N90, top-100, N>5%, and numerical rank of the 256 x 256 response table for the four n = 16 games, both metrics (SI Tables S2/S3) |
| `_top_dividends.sh`, `_co_share.py`, `_cum_share.py` | named top dividends, CO-touching mass share, cumulative mass |

### Local vs exact, allocation, optimisation

| script | role |
|---|---|
| `_ddm_predictions.py`, `_ddm_step.py` | per-window T1 / T2 predictions from the 512 fractional runs; step-size check |
| `_hddm_base.py`, `rerun_hddm_baseline_h.sh` | production d3 baseline for the city audit: re-runs the all-on state and the 32 single-window cases and writes `hddm_h_base_*.csv` / `hddm_h_single_*.csv`; `_hddm_cities.py`, `_hddm_strata.py` and `_hddm_amplitude.py` read them for the diagonal second difference |
| `_hddm_cities.py`, `_hddm_amplitude.py`, `_hddm_strata.py` | T1/T2 scored on every coalition of the city games; error dependence on package composition |
| `_frozen_window_check.py`, `_frozen_rho.py`, `_frozen_base.py` | validity of the frozen maximizing-window approximation |
| `_error_structure.py`, `_single_vs_joint.py` | structure of the local error; single-window vs joint response |
| `_optimal_plan.py`, `_optimal_trunc.py` | exact budget-constrained optimum, greedy ranking, and order-q truncated selection (writes `results_optimal_plan.*`, `results_optimal_trunc.*`, `figs/fig_optimal.*`) |
| `attrib_oracle.py` | exact Shapley / Owen values from enumeration |
| `_shapley_taylor.py` | k-truncated Shapley–Taylor values and their error |

### Robustness and audits

| script | role |
|---|---|
| `_dt150_check.py` | outer-step convergence (150 / 300 / 600 s) of the all-on MDA8 |
| `_night_sink_proxy.py`, `_sink_budget.py` | nocturnal sink / deposition budget and the halved nocturnal timescale refit |
| `_realism_check.py` | synthetic scenarios inside the range spanned by the two anchored cities |
| `_kernel_spread.py`, `_tail_impute.py`, `_mlmc.py`, `_mlmc_levels.py` | kernel discretisation spread, tail treatment, multi-level sampling arithmetic |
| `_skill_audit.py`, `_surrogate_cv.py`, `_baselines_city.py`, `_sampler_city.py` | greedy/surrogate baselines and their cross-validated skill |
| `_diurnal_audit.py`, `_mda8_wincheck.py`, `_grid_check.sh`, `_d3_conv.py` | metric-convention and spin-up checks (window containment, 5-min grid, 288 vs 289-point daily mean) |
| `_g3_conservation.py` | G3 closed-box elemental check from `cb05_Main.f90` dumps (`g3/cb05_t0.dat`, `g3/cb05_tend.dat`): stoichiometric validation of the N/C vectors and total C/N closure errors (`results_conservation.txt`) |

### Figures

All nine manuscript figures reproduce directly from the released tables and `ekma_grids.npz` with zero chemistry runs (outputs go to `figs/`):

| script | output |
|---|---|
| `_gen_ekma_grids.py` + `_fig_ekma.py` | `fig_ekma.{pdf,png}` (Fig. 1: hourly-MDA8 EKMA isopleths and finite-jump vectors) |
| `_fig_obs_fit.py` | `fig_obs_fit.{pdf,png}` (Fig. 2: observed vs. calibrated diurnal composites for Dallas and Deer Park) |
| `_fig_merged.py` | `fig_spectrum.{pdf,png}` (Fig. 3: interaction spectrum by order) and `fig_windows.{pdf,png}` (Fig. 4: single-window MDA8 effects) |
| `_fig_trunc_cities.py` | `fig_trunc_cities.{pdf,png}` (Fig. 5: attribution-level truncation error) |
| `_fig_cities_lvg_h.py` | `fig_cities_lvg.{pdf,png}` (Fig. 6: local $T_1$/$T_2$ vs. exact single-window shutdown) |
| `_fig_failure_map.py` | `fig_failure_map.{pdf,png}` (Fig. 7: Dallas sign-error stratification and $n_{\mathrm{NO}_x}\times n_{\mathrm{VOC}}$ error heatmaps) |
| `_fig_alloc.py` | `fig_alloc.{pdf,png}` (Fig. 8: Shapley and two-level Owen allocations) |
| `_optimal_plan.py` | `fig_optimal.{pdf,png}` (Fig. 9: budget-constrained optimal control schedules) |

## Environment

- Analysis & figures (zero chemistry runs): Python 3 (`pip install -r requirements.txt`: `numpy`, `scipy`, `matplotlib`).
- Chemistry campaigns (optional, to regenerate raw tables): Linux or WSL2 Ubuntu with `gfortran` and KPP 3.5.0; builds live in `/root/kpp7*` (created by `build_kpp7.sh`).
- Observation puller: `_aqs_pull_par.py` reads EPA AQS credentials from environment variables `AQS_EMAIL` and `AQS_KEY` (not needed to reproduce the manuscript because derived `obs_*_cb05.csv` and `met_*.csv` composites are included).
- Integration: 3 simulated days, 300-s outer step, first 48 h spin-up; MDA8 from hourly means with 8-h right-endpoint windows.

## Reproducing

1. **All paper diagnostics and figures from released tables** (works out of the box on Windows/Linux/macOS after `pip install -r requirements.txt`):
   - Diagnostics: run `_kppwork/_errv_full.py`, `_city_spectrum.py`, `_city_trunc.py`, `_spec_stats.py`, `_optimal_plan.py`, `_optimal_trunc.py`, `_owen_city.py`, `_hddm_cities.py`, `_hddm_strata.py`, `_hddm_amplitude.py`, `_g3_conservation.py`.
   - Figures: run `_kppwork/_fig_ekma.py`, `_fig_obs_fit.py`, `_fig_merged.py`, `_fig_trunc_cities.py`, `_fig_cities_lvg_h.py`, `_fig_failure_map.py`, `_fig_alloc.py`, `_optimal_plan.py`.
2. **Full chemistry campaigns from scratch** (requires KPP 3.5.0 + `gfortran` in Linux/WSL2):
   - Build box model (`_kppwork/build_kpp6.sh`, `build_kpp7.sh`, `build_kppa.sh`).
   - Fit city anchors (`_fit_anchor.py`, with `RH_H2O=70.845` for `dallas_2016w`).
   - Run 65,536-coalition sweeps (`gen_n16.py` / `_gen16_city.py` + `sweep_hm.sh`), 512-run Taylor sweeps (`_gen_hddm_city.py` + `sweep_hddm_city_h.sh` + `rerun_hddm_baseline_h.sh`), EKMA grids (`_gen_ekma_grids.py`), and step-size check (`_dt150_check.py`).

Every number reported in the manuscript and Supplement traces to a `results_*.txt`/`.csv` file generated by these scripts from the released tables and observation composites.

## License and Citation

Code is licensed under the MIT License; released datasets and figures are licensed under CC-BY-4.0 (see [LICENSE](LICENSE)).

Archive DOI: Zenodo `10.5281/zenodo.24723736` (update to the release tag accompanying the final manuscript).
