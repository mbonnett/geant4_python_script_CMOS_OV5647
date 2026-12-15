# Python scripts: PhD thesis version (2026)

Analysis scripts used in the PhD thesis *Particle detection and detailed simulation in Geant4 with the OV5647 sensor based on low-cost CMOS technology* (M. R. Bonnett Del Alamo, PUCP, 2026). The scripts in `../Python_script` correspond to the published article (JINST 20 (2025) P06004); this folder keeps the revised versions used for the thesis.

Requirements: Python 3 with `numpy`, `scipy` and `matplotlib`.

## Scripts

### Simulation output and emitted spectra

| Script | What it does |
|---|---|
| `hist_emit_edep_enery_mar_30_2025.py` | Reads the Geant4 text output (emitted and deposited energies) and saves the per-event data as compressed `.npz` files. |
| `2plot_dat_energ_emit_elect_nov_16_2026r.py` | Compares the simulated emitted electron spectrum with the reference spectrum (sum-normalized histograms, chi-square with explicit error, Q-Q plot; Cs137 cut at 50 keV). Run once with `source='Sr90'` and once with `source='Cs137'`. |
| `metricas_espectros.py` | Module with agreement metrics between simulated and reference spectra that do not depend on the arbitrary scale of the reference (D_max, Wasserstein distance, relative difference per bin). |
| `analiza_bajas_energias_standalone.py` | Analyzes the low-energy component of Cs137 from already simulated energies (no new simulation). Needs `metricas_espectros.py`. |
| `figuras_y_datos_adicionales.py` | Overlaid spectra and relative difference per bin for each source. Needs `metricas_espectros.py`. |

### Detector response: data vs. simulation

| Script | What it does |
|---|---|
| `prom_plot_sim_23_ene_2025_rev.py` | Averages the simulation runs and plots them against the experimental histograms (ADC, cluster size, energy). |
| `prom_comp_plot_sim_obs_19_sep_2026_rev_ok.py` | Compares data and simulation for Sr90 and Cs137: pixel ADC, cluster size and maximum ADC per cluster. |
| `prom_ADC_plot_obs_vs_sim_10_abr_2025_rev.py` | ADC distribution of data vs. simulation and the histogram of (data - sim)/sigma. |
| `fit_inv2_mean_std_rev2.py` | Fits an inverse-square model to the observables as a function of source-detector distance, for data and simulation. |

### ADC histograms with 1-ADC bins

These scripts read the `.npy` histograms (dictionary `{'bins', 'counts'}`) of data (`obs`), simulation (`sim`, runs `_s0`, `_s1`, ...) and background (`bg`).

| Script | What it does |
|---|---|
| `adc1bin_common.py` | Shared functions (reading, sums over runs, chi-square with nuisance). |
| `adc1bin_io.py` | Reading of the histograms and file-name conventions. |
| `plot_adc_vs_sim.py` | "Pixels number vs ADC": data vs. simulation and background, with the (data - sim)/sigma panel. |
| `plot_pulls_hist.py` | Histogram of (data - sim)/sigma with a Gaussian fit. |
| `adc_pixeles_datos_vs_sim.py` | Data, simulation and background on a log scale, and the data/simulation ratio. |
| `adc_pulls_datos_vs_sim.py` | Pulls for Sr90 and Cs137 with the activity nuisance (20 % prior). |
| `ajuste_escala_adc.py` | Consistency check of an effective ADC scale factor (s = K_nominal / K_real). It is not a measurement of K. |
| `adc_escala_efectiva.py` | Chi-square profile of the effective scale factor with bounded nuisance. Needs `ajuste_escala_adc.py`. |
| `escala_efectiva_npy.py` | Saturation and effective ADC/energy scale tests using all simulation runs. |

## Data folder

The scripts in the last group look for the histograms in `C:\nov_2026\data_adc_1bin` by default. To use another folder:

```
python plot_adc_vs_sim.py --dir path/to/data_adc_1bin
```

or set the environment variable `ADC1BIN_DIR` before running `adc_pixeles_datos_vs_sim.py`, `adc_pulls_datos_vs_sim.py` or `adc_escala_efectiva.py`.

The other scripts set their input folders in variables near the beginning of each file; edit them before running. Raw frames are not included in this repository.

Keep all scripts in the same folder: several of them import `adc1bin_common.py`, `adc1bin_io.py`, `ajuste_escala_adc.py` or `metricas_espectros.py`.
