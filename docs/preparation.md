# From archived observations to the analysis tables

## Scope

The portable analysis starts at the two CSV files in `data/`. Figures 1–3, Figure S1, the regional statistics and the fitted reference curves can be recalculated from these files. The original archive downloads, rejected sample measurements, historical station memberships and full satellite fields are outside this repository. The input overview in Table S1 and the first selection steps in Table S2 use recorded totals.

## How the HPLC data were prepared

1. The 14 archival collections contributed 217,058 input records. The IN2023_V06 voyage contributed a separate 85. Harmonisation standardised coordinates, depths, UTC timestamps and pigment concentrations in mg m⁻³. Negative concentrations were treated as missing. HPLC and fluorometric Chl-a remained separate. Records with a known date but no clock time received a flag and a timestamp of 12:00 UTC.
2. Cross-source screening covered collections 1–14. Observations were linked within 200 m and 5 minutes. If either time was unknown, a difference of up to one calendar day was allowed. Known depths had to agree within 1 m. Nominal surface observations with unknown depth could match observations from the upper 10 m.
3. Linked records formed groups. The representative record had the largest number of measured variables. Ties favoured valid accessory totals, observed times, HPLC Chl-a and then input order. For accessory totals, valid totals took precedence over incomplete totals. A sample coefficient of variation of at least 50% for any repeated measurement excluded the group. Consistent repeats were averaged. Single values were retained.
4. There were 151,916 unpaired records, 23,725 retained groups and 2,734 excluded groups. The 175,641 retained records plus the 85 separately processed voyage records yielded 175,726. The voyage was counted as source 15.
5. Selection of the upper 10 m required valid positions and dates. The surface grouping step combined observations by station across depths. The same spatial and time criteria applied, with date-only matches restricted to the same UTC day. The 59 voyage surface samples were kept individually. The combined table contained 100,470 surface records.
6. The HPLC screen retained 45,881 observations. Chl-a had to fall between 0.001 and 100 mg m⁻³ inclusive. The accessory pigment screen used the original F_TA flag. If the total was unavailable, at least four diagnostic pigments had to be positive.
7. The ratio screen used ordinary least squares on log₁₀ total accessory pigments versus log₁₀ HPLC Chl-a. The fit used 27,152 positive totals from sources 1–14. A residual exceeding two residual standard deviations in magnitude excluded a record. The screen excluded 1,268 observations and retained 500 unevaluated records. No partial sum replaced a missing total.
8. All seven diagnostic pigments had to be finite and nonnegative, with at least one positive value. This left 19,817 records. Restricting dates to the available product period of 4 September 1997 through 17 July 2026 left 17,454 eligible samples. The accepted matchups extend from September 1997 to March 2026.

## How the satellite estimates were prepared

The original extraction used the nearest pixel and its neighbours in a 3 by 3 window, across the daily fields available within ±24 hours. At least 25% of all possible space–time values had to be finite and positive. The screen removed values with absolute z-scores greater than 1.5 in one pass. Both the 25% requirement and a CV no greater than 0.20 then applied. The calculation used population standard deviations. The final estimate was the arithmetic mean of retained values.

A separate tile inventory records requests for the 4,188 distinct NetCDF filenames linked to the 17,454 candidates. It includes one file that was unavailable during the original run. The 25% denominator uses the actual number of selected fields. Product version, spatial coverage and time bounds matter for reproducing the windows.

## Optional preparation code

These scripts are independent of the main notebook.

- `harmonisation.py` illustrates the two grouping rules for a table that already has standard field names, units, source flags and timestamps. Its function `group_surface_samples(records)` expects sources 1–14 with the fields in the data dictionary plus chla_hplc, chla_fluor, tacc_hplc and flag_time. A flag_time of 1 identifies dates without observed times. Source-specific readers and the original 217,058 individual records are outside this package. This example was checked on small cases. Its output has no historical station identifiers and has not replaced any original observations.
- `quality_control.py` rebuilds the two CSV files and the source counts with additional inputs `inputs/surface.csv.gz` and `inputs/windows.csv`. These contain grouped samples before selection and the stored window diagnostics. The script recalculates the pigment ratio screen, checks the stored flags and reapplies the acceptance criteria to the window summaries. It requires separate access to those two preparation files.
- `satellite_windows.py` requires the two analysis inputs, the separate `data/tile_index.csv` and original NetCDF tiles in `tiles/`. Run `python code/preparation/satellite_windows.py` from the package folder. It reports how many windows could be checked and writes `results/tile_check.csv`. The CSV includes only windows with a tile available locally. Use the version and exact tile boundaries from the original extraction for comparisons.

## Finding the SeaBASS observations

The [SeaBASS experiment index](https://seabass.gsfc.nasa.gov/experiment/) provides access to the collections. The detailed file inventory is kept separately. We identified candidate source files by pairing the dates, times and positions of samples labelled SeaBASS with the original archive records. Time was compared to the second in UTC and coordinates to six decimal places. Each of the 6,672 eligible samples under that label matched a single experiment after normalising capitalisation. More than one bottle or file could match a single sample. The inventory includes 597 candidate files across 89 experiment names and 2,920 successful matchups.

Check the original file headers for contributor information. Source labels do not recover every member of a merged group. See the [SeaBASS data policy](https://seabass.gsfc.nasa.gov/wiki/Access_Policy) and [Werdell et al. (2003)](https://doi.org/10.1029/2003EO380001).
