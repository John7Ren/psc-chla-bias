# Data dictionary

The CSV files use UTF-8, a comma delimiter and a header row. Empty numeric fields indicate missing values or tests that were not evaluated. A measured zero is a value. Preserve full numerical precision when reading and writing the files.

## Observations

| Field | Meaning |
|---|---|
| idx | Identifier shared by the input tables and tile index. Original IDs have gaps. They are not bottle numbers. |
| source_collection | Processing label in metadata/sources.csv. After merging duplicates, the label represents the selected source record. |
| time | UTC timestamp. A date-only observation was assigned noon UTC during harmonisation. |
| lat, lon | Latitude and longitude in decimal degrees north and east, respectively. West longitudes are negative. |
| depth | Depth in metres. Samples grouped in the upper 10 m were assigned to 0 m. The voyage samples retained their recorded surface depths. |
| C, C_sat | HPLC and satellite chlorophyll-a concentrations in mg m⁻³. |
| fuco_p1, perid_p2 | Fucoxanthin and peridinin in mg m⁻³. |
| hexfuco_p3, butfuco_p4 | 19′-hexanoyloxyfucoxanthin and 19′-butanoyloxyfucoxanthin in mg m⁻³. |
| allo_p5, chlb_p6, zea_p7 | Alloxanthin, chlorophyll b and zeaxanthin in mg m⁻³. The voyage uses total chlorophyll b for chlb_p6. |
| F_TA | Original accessory pigment flag. Zero denotes a pass. A record with a missing total could also pass using at least four positive diagnostic pigments. |
| F_Rat | Ratio test. Zero denotes a pass. A blank denotes an unevaluated test. All failed tests were excluded before matching. |

## Satellite matching

| Field | Meaning |
|---|---|
| time_count | Number of daily fields selected within 24 hours either side of sampling. |
| spatial_pixel_count | Number of spatial positions in the extracted window for one field. |
| possible_value_count | Number of space–time positions before excluding invalid values. |
| valid_count, valid_count_z | Counts of finite positive values before and after the outlier check. A later count can be zero if an earlier criterion failed. |
| matchup_cv | Population standard deviation divided by the mean of the remaining satellite values. This is a ratio, without a factor of 100. |
| match_status | The first failed criterion or ok for an accepted pair. See the table below. |
| file | Original NetCDF tile name. The optional tile check uses data/tile_index.csv. Both the index and the original tiles are separate from the repository. Tile bounds are in decimal degrees and dates are UTC. |

| match_status | Count | Meaning |
|---|---:|---|
| ok | 7,459 | All criteria passed |
| too_few_valid_pixels | 7,753 | Fewer than 25% initially valid |
| too_few_after_z_screen | 203 | Fewer than 25% remained after screening |
| cv_too_high | 2,037 | Final CV exceeded 0.20 |
| missing_nc_file | 2 | Tile unavailable during the original matchup run |

## Derived quantities

- B is log₁₀(C_sat) − log₁₀(C). A negative value indicates underestimation. MdAPE and MdRPE are median absolute and signed relative percentage errors on the original concentration scale.
- pico_frac, nano_frac and micro_frac are fractions of total Chl-a on a 0–1 scale. They sum to one. Fields ending in `_frac_residual` are the observed fraction minus its fitted global mean at the same HPLC Chl-a. Multiply by 100 for percentage points.
- N_matchup counts all successful pairs. N_90 counts those between the global 5th and 95th percentiles of log₁₀ HPLC Chl-a, including both limits. The notebook derives these limits from the full sample.
- Under_below and Under_above count negative biases within each group. Divide each by its own N_below or N_above. Delta is the above-group probability minus the below-group probability in percentage points. The joint percentages in central_rates.csv use all central-range matchups in a region as the denominator.
- Figure 3 uses a two-sided wild cluster bootstrap with year–month clusters and Holm adjustment across the 27 comparisons. The plotted significance flag uses p_wild_holm below 0.05. Other test columns are diagnostics.
- In rates_three.csv, bin 0 pools the central range. Bins 1–3 denote low, intermediate and high concentrations. Internal boundaries are 10^(−2/3) and 1 mg m⁻³. A point on a boundary enters the lower group. The figure shows a linked contrast only if each side has at least 10 matchups. An empty group has no probability.
