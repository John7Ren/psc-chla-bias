"""Check original daily CHL tiles against saved window summaries.

Place the NetCDF files in tiles/ and run from the package folder.
The CSV lists only rows for which the original tile is present.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr


def screen(values):
    # The denominator includes every time and pixel in the window.
    required = max(1, int(np.ceil(0.25 * values.size)))
    valid = values[np.isfinite(values) & (values > 0)]
    if len(valid) < required:
        return "too_few_valid_pixels", np.nan

    mean = valid.mean()
    sd = valid.std(ddof=0)
    if sd > 0:
        valid = valid[np.abs((valid - mean) / sd) <= 1.5]
    if len(valid) < required:
        return "too_few_after_z_screen", np.nan
    if valid.std(ddof=0) / valid.mean() > 0.20:
        return "cv_too_high", np.nan
    return "ok", valid.mean()


def get_window(chl, row):
    time = pd.Timestamp(row.time).tz_convert("UTC").tz_localize(None)
    dates = np.abs(chl.time.values - time.to_datetime64()) <= np.timedelta64(24, "h")
    y = np.abs(chl.latitude.values.astype(float) - row.lat).argmin()
    distance = (chl.longitude.values.astype(float) - row.lon + 180) % 360 - 180
    x = np.abs(distance).argmin()
    window = chl.isel(time=np.flatnonzero(dates),
                      latitude=slice(max(0, y - 1), y + 2),
                      longitude=slice(max(0, x - 1), x + 2))
    return window.values.astype(float)


def main():
    qc = pd.read_csv("data/hplc_qc.csv", float_precision="round_trip")
    matched = pd.read_csv("data/satellite_hplc_matchups.csv", float_precision="round_trip")
    files = pd.read_csv("data/tile_index.csv")
    d = qc.merge(files, on="idx", validate="one_to_one")
    assert len(d) == len(qc)
    records = []
    for name, group in d.groupby("file"):
        path = Path("tiles") / name
        if not path.is_file():
            continue
        with xr.open_dataset(path) as data:
            chl = data["CHL"].isel(depth=0, drop=True) if "depth" in data["CHL"].dims else data["CHL"]
            chl = chl.transpose("time", "latitude", "longitude").sortby("time")
            for row in group.itertuples():
                values = get_window(chl, row)
                if values.size == 0:
                    raise ValueError(f"No satellite data within 24 hours for row {row.idx}")
                status, estimate = screen(values)
                records.append([row.idx, status, estimate])

    if not records:
        raise FileNotFoundError("Place the original NetCDF tiles in tiles/. See docs/preparation.md.")
    checked = pd.DataFrame(records, columns=["idx", "recomputed_status", "recomputed_C_sat"])
    checked = checked.merge(d[["idx", "match_status"]], on="idx")
    checked = checked.merge(matched[["idx", "C_sat"]], on="idx", how="left")
    checked["agrees"] = ((checked.match_status == checked.recomputed_status)
                         & np.isclose(checked.C_sat, checked.recomputed_C_sat,
                                      atol=1e-12, rtol=1e-10, equal_nan=True))
    Path("results").mkdir(exist_ok=True)
    checked.to_csv("results/tile_check.csv", index=False)
    print(len(checked), "of", len(qc), "windows checked")
    print(checked.agrees.value_counts())


if __name__ == "__main__":
    main()
