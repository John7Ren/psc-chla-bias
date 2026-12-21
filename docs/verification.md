# Reproduction checks

On 21 December 2026, an independent execution of the distributed notebook on NCI Gadi reproduced all three main figure PNGs and 16 numerical CSV outputs byte for byte against the working analysis. The comparison used the local Figure 1 with the enlarged map inset. The global regressions used all 7,459 pairs. The graphic layout does not affect the calculations.

A separate execution of the Figure S1 script reproduced the source PDF with Arial. All 27 pooled comparisons, 81 concentration-specific comparisons, 162 counts, 161 defined percentages and one empty group were checked. Sixty-six of the 81 concentration-specific comparisons met the minimum size for a displayed difference. The three supporting tables agreed with the original counts and regional statistics. The source 15 note clarifies the distinction between voyage metadata and the HPLC data.

The preparation check started with 100,470 grouped surface records. It reproduced the HPLC screening counts, all ratio-test exclusions, satellite selection statuses and both analysis tables. The 14 individual windows with original tiles still available for this check agreed with the stored decisions and accepted means. Re-extraction of every window and reconstruction of the original duplicate groups were outside this check.

## Tested software

The main notebook ran in Python 3.11.13 with NumPy 2.4.4, pandas 3.0.2, SciPy 1.17.1, Matplotlib 3.10.9, Cartopy 0.25.0, statsmodels 0.14.6, lmfit 1.3.4, threadpoolctl 3.6.0 and IPython 9.13.0. The optional tile comparison used xarray 2025.9.0 and netCDF4 1.7.4. The QC script was also tested with pandas 2.2.3.

Figure S1 was drawn with Python 3.12.16, NumPy 2.3.5 and ReportLab 4.4.10. Its fallback font is Helvetica. The count and percentage checks also passed with that font. The environment file specifies compatible package series for a single installation. The individual programs were tested in the environments above. A fresh installation from the combined file has not been tested.

PDF timestamps, fonts and numerical libraries can change file bytes. Compare the numerical summaries first. The resampling seeds and numbers of draws are fixed in the notebook.
