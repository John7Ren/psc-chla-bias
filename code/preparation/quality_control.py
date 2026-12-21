"""Rebuild the two analysis inputs from grouped near-surface HPLC and satellite records."""
from pathlib import Path
import numpy as np
import pandas as pd

source = Path("inputs")
out = Path("rebuilt")
out.mkdir(exist_ok=True)
dp = ["fuco_p1", "perid_p2", "hexfuco_p3", "butfuco_p4", "allo_p5", "chlb_p6", "zea_p7"]

# These records have already been grouped across sources and depths.
samples = pd.read_csv(source / "surface.csv.gz", float_precision="round_trip")
counts = {"surface": samples.source_collection.value_counts()}
assert len(samples) == 100470 and samples.idx.is_unique

samples = samples[samples.chla_hplc.notna()].copy()
counts["HPLC"] = samples.source_collection.value_counts()
valid = samples.chla_hplc.between(0.001, 100) & samples.flag_chla_hplc.eq(1)
samples = samples[valid & samples.F_TC.eq(0)].copy()
counts["Chla"] = samples.source_collection.value_counts()

# F_TA uses the original accessory pigments. Fall back to the seven measured
# diagnostic pigments only where the total accessory concentration is missing.
positive = (samples[dp] > 0).sum(axis=1)
fallback = samples.tacc_hplc.isna() & (positive >= 4)
samples = samples[samples.F_TA.eq(0) | fallback].copy()
counts["pigment"] = samples.source_collection.value_counts()

# Refit the ratio test on positive totals from sources 1–14.
test = (samples.tacc_hplc > 0) & (samples.source_collection != "in2023_v06")
x = np.log10(samples.loc[test, "chla_hplc"])
y = np.log10(samples.loc[test, "tacc_hplc"])
slope, intercept = np.polyfit(x, y, 1)
residual = y - (intercept + slope * x)
limit = 2 * np.sqrt((residual**2).sum() / (len(x) - 2))
fail = residual.abs() > limit
assert samples.F_Rat.notna().equals(test)
assert fail.equals(samples.loc[test, "F_Rat"].eq(1))
print("Ratio test", len(x), "tested,", (~test).sum(), "untested, threshold", limit)
samples = samples.drop(index=fail[fail].index)
counts["ratio"] = samples.source_collection.value_counts()
counts["ratio_untested"] = samples.loc[samples.F_Rat.isna(), "source_collection"].value_counts()

# Zero is valid. A missing or negative concentration disqualifies the sample.
p = samples[dp]
valid = np.isfinite(p).all(axis=1) & (p >= 0).all(axis=1) & (p > 0).any(axis=1)
samples = samples[valid & samples.flag_dp_hplc.eq(1)].copy()
counts["DP"] = samples.source_collection.value_counts()
dates = samples.time.str.slice(0, 10)
samples = samples[dates.between("1997-09-04", "2026-07-17")].copy()
counts["coverage"] = samples.source_collection.value_counts()
assert samples.depth.between(0, 10).all()

# Reapply the acceptance criteria to the original window summaries.
windows = pd.read_csv(source / "windows.csv", float_precision="round_trip")
assert windows.idx.tolist() == samples.idx.tolist()
d = samples.merge(windows, on="idx", validate="one_to_one")
required = np.ceil(0.25 * d.possible_value_count).clip(lower=1)
status = np.select(
    [d.possible_value_count == 0, d.valid_count < required,
     d.valid_count_z < required, d.matchup_cv > 0.20],
    ["missing_nc_file", "too_few_valid_pixels", "too_few_after_z_screen", "cv_too_high"],
    default="ok"
)
assert (status == d.match_status).all()
assert (d.matchup_cv[d.valid_count_z >= required].notna()).all()
matched = d[status == "ok"].copy()
assert matched.chl_gc.gt(0).all() and matched.gc_coast_distance_class.isin([0, 1, 2, 3]).all()
assert len(d) == 17454 and len(matched) == 7459

# Keep just the columns needed for the map, matching audit and pigment analyses.
keys = ["idx", "source_collection", "time", "lat", "lon", "depth"]
audit = ["time_count", "spatial_pixel_count", "possible_value_count", "valid_count",
         "valid_count_z", "matchup_cv", "match_status"]
d[keys + audit].to_csv(out / "hplc_qc.csv", index=False, float_format="%.17g")
matched = matched.rename(columns={"chla_hplc": "C", "chl_gc": "C_sat"})
fields = keys + ["C", "C_sat"] + dp + ["F_TA", "F_Rat"]
matched[fields].to_csv(out / "satellite_hplc_matchups.csv", index=False, float_format="%.17g")
budget = pd.DataFrame(counts).fillna(0).astype(int).sort_index()
budget.to_csv(out / "screening_by_source.csv", index_label="source_collection")
print(budget.sum())
print(d.match_status.value_counts())
