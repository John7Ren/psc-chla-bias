"""Core grouping rules for standardized records from sources 1–14.

This optional illustration starts after source-specific unit and column conversions.
The main analysis uses separately processed observations. See docs/preparation.md.
"""
from math import radians, sin, cos, asin, sqrt
from datetime import timedelta
from collections import defaultdict

import numpy as np
import pandas as pd

pigments = ["fuco_p1", "perid_p2", "hexfuco_p3", "butfuco_p4",
            "allo_p5", "chlb_p6", "zea_p7"]
measurements = ["chla_hplc", "chla_fluor", "tacc_hplc"] + pigments


def same_sample(a, b, surface):
    """Compare records from the same or adjacent UTC days."""
    if not surface and a.source_collection == b.source_collection:
        return False
    if a.flag_time == 1 or b.flag_time == 1:
        days = abs((a.time.date() - b.time.date()).days)
        if days > (0 if surface else 1):
            return False
    elif abs(a.time - b.time) > timedelta(minutes=5):
        return False

    # Great-circle separation on a spherical Earth, in metres.
    lat1, lat2 = radians(a.lat), radians(b.lat)
    dlon = radians(b.lon - a.lon)
    h = sin((lat2 - lat1) / 2)**2 + cos(lat1) * cos(lat2) * sin(dlon / 2)**2
    if 2 * 6371008.8 * asin(sqrt(min(1, h))) > 200:
        return False
    if surface:
        return True
    if pd.isna(a.depth):
        return a.nominal_surface and (b.nominal_surface if pd.isna(b.depth) else b.depth <= 10)
    if pd.isna(b.depth):
        return b.nominal_surface and a.depth <= 10
    return abs(a.depth - b.depth) <= 1


def groups(d, surface):
    """Link matching rows. A row without a matching neighbour stays on its own."""
    days = defaultdict(list)
    neighbours = [[] for _ in range(len(d))]
    for row in d.itertuples():
        if pd.isna(row.time) or pd.isna(row.lat) or pd.isna(row.lon):
            continue
        day = row.time.date()
        for offset in [-1, 0, 1]:
            for other in days[day + timedelta(days=offset)]:
                if same_sample(row, other, surface):
                    neighbours[row.Index].append(other.Index)
                    neighbours[other.Index].append(row.Index)
        days[day].append(row)

    labels = np.full(len(d), -1)
    for start in range(len(d)):
        if labels[start] >= 0:
            continue
        pending = [start]
        while pending:
            i = pending.pop()
            if labels[i] < 0:
                labels[i] = start
                pending.extend(neighbours[i])
    return labels


def combine(frame, surface=False):
    """Choose a source label, exclude inconsistent groups and average measurements."""
    d = frame.reset_index(drop=True).copy()
    d["group"] = groups(d, surface)
    d["complete"] = d[measurements].notna().sum(axis=1)
    d["good_total"] = d.F_TA.eq(0)
    d["timed"] = d.flag_time.eq(0)
    d["hplc"] = d.chla_hplc.notna()
    order = ["complete", "good_total", "timed", "hplc"]
    ranked = d.sort_values(order, ascending=False, kind="stable")
    base = ranked.drop_duplicates("group").set_index("group").sort_index()

    # Prefer valid accessory totals when both complete and partial totals occur.
    good = d.good_total & d.tacc_hplc.notna()
    have_good = good.groupby(d.group).transform("any")
    d.loc[have_good & ~good, "tacc_hplc"] = np.nan
    g = d.groupby("group")
    mean = g[measurements].mean()
    cv = g[measurements].std(ddof=1) / mean
    conflict = (cv >= 0.5).any(axis=1)
    base[measurements] = mean
    base["F_TA"] = (~good.groupby(d.group).any()).astype(int)
    if surface:
        base["depth"] = 0.0
    else:
        base["min_depth"] = g.depth.min()
        base["max_depth"] = g.depth.max()
        base["allow_unknown_depth"] = d.source_collection.isin(
            ["valente_v3", "nomad_v2", "kramer_v2", "gepco"]
        ).groupby(d.group).any()
    print(len(d), "records,", len(base), "groups,", conflict.sum(), "excluded groups")
    return base.loc[~conflict].drop(columns=order).reset_index(drop=True)


def group_surface_samples(records):
    """Apply cross-source screening first, then combine measurements by station."""
    d = records.copy()
    d["time"] = pd.to_datetime(d.time, utc=True, format="mixed")
    d[measurements] = d[measurements].where(np.isfinite(d[measurements]) & (d[measurements] >= 0))
    d["nominal_surface"] = d.source_collection.isin(["valente_v3", "nomad_v2", "gepco"])
    deepest = d.groupby("source_collection").depth.transform("max")
    d["nominal_surface"] |= deepest.fillna(0) <= 10
    merged = combine(d)
    valid = merged.time.notna() & merged.lat.between(-90, 90) & merged.lon.between(-180, 180, inclusive="left")
    shallow = (merged.min_depth >= 0) & (merged.max_depth <= 10)
    nominal = merged.min_depth.isna() & merged.allow_unknown_depth
    return combine(merged[valid & (shallow | nominal)], surface=True)
