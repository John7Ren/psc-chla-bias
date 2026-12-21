# Phytoplankton size fractions and satellite chlorophyll-a bias

Analysis code for *Global association between phytoplankton size class deviation and satellite chlorophyll-a bias* by Jiongqiu Ren, Christina Schallenberg, Tyler Rohr and Peter G. Strutton.

The analysis compares satellite chlorophyll-a (Chl-a) estimates with measurements from high-performance liquid chromatography (HPLC). It tests how often satellites underestimate Chl-a when each phytoplankton size fraction falls below or exceeds the global mean at a comparable Chl-a concentration.

## Inputs

The two processed data files are distributed separately. Create a directory named `data` next to `analysis.ipynb` and place these files in it before running the analysis.

| File | Contents |
|---|---|
| `data/hplc_qc.csv` | 17,454 eligible near-surface samples and their satellite screening outcomes |
| `data/satellite_hplc_matchups.csv` | 7,459 accepted matchups with satellite Chl-a, HPLC Chl-a and seven diagnostic pigments |

Keep both files in their original row order to reproduce the bootstrap samples. The [data dictionary](docs/data_dictionary.md) explains the variables and units. Access to the processed observations is being arranged. The two inputs are required to reproduce the figures.

## Run the analysis

Open a terminal in the repository directory. Create the environment once and start JupyterLab.

```sh
conda env create -f environment.yml
conda activate paper02
jupyter lab analysis.ipynb
```

Run all cells in order with the `paper02` environment. The bootstrap calculations take several minutes. Cartopy may download the Natural Earth land polygons the first time it draws the map.

After the notebook finishes, run the following commands from the same directory in a second terminal.

```sh
conda activate paper02
python code/figure_s1.py
```

The notebook and script write to `results/`. Rerunning them replaces earlier outputs there.

| Output | File in `results/` |
|---|---|
| Figure 1 | `fig_1_matchup.pdf` |
| Figure 2 | `fig_2_regional_pattern_5x6.pdf` |
| Figure 3 | `fig_3_psc_bias_deviation.pdf` |
| Figure S1 | `figureS1_probabilities.pdf` |
| Tables S1–S3 | `tableS1.csv`, `tableS2.csv`, `tableS3.csv` |

## Check the results

The full sample has a median absolute percentage error of 33.53% and a median relative percentage error of −8.99%. The central 90% of measured Chl-a concentrations includes 6,713 matchups. Figure 3 and Figure S1 use these matchups to compare underestimation probabilities.

If you have the eight comparison CSVs from the separate review package, place them in `reference/` and run `python code/check.py`. See the [verification notes](docs/verification.md) for software versions and checks.

## Sources and preparation

The [source inventory](metadata/sources.csv) lists the 15 in situ collections. Satellite Chl-a comes from the [Copernicus Marine GlobColour product](https://doi.org/10.48670/moi-00280), version 202603, daily Level 3 multisensor data at 4 km resolution. Please cite the original data providers and follow their terms of use.

The [preparation notes](docs/preparation.md) describe how we combined and screened observations. The scripts in `code/preparation/` illustrate or check individual steps using separate inputs. The notebook uses recorded counts for the early screening steps in Table S2.

Before committing changes to the notebook, clear all cell outputs. Keep observations, generated figures and local input files outside version control.
