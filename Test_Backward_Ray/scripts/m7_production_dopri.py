#!/usr/bin/env python3
"""Stratified forward-DOPRI5 cross-check of the backward reference and methods."""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m7_production_common as common
from scripts import m7_production_collect as collect
from tbr.atmosphere import dispersion_factors

METHODS = ("c8", "m4_500", "m4_800", "m5", "c8_cert", "m4_500_cert", "m4_800_cert")


def select(data, count, seed):
    labels = collect.geometry_labels(data)
    strata = {}
    for i, lab in enumerate(labels):
        key = (lab["zenith_bin"], lab["branch"])
        strata.setdefault(key, []).append(i)
    rng = np.random.default_rng(seed)
    chosen = set()
    per = max(1, count // max(1, len(strata)))
    for key in sorted(strata):
        idx = np.asarray(strata[key])
        take = rng.choice(idx, size=min(per, len(idx)), replace=False)
        chosen.update(int(v) for v in take)
    for i, lab in enumerate(labels):
        if lab["near_rim"] and len(chosen) < count + 40:
            chosen.add(i)
    return np.asarray(sorted(chosen)[:count + 40], dtype=int)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", type=Path, nargs="+", required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--spline", type=Path, default=ROOT / "ref" / "spline50.txt")
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--rows-output", type=Path,
                        default=Path("/scratch/general/vast/u1520754/tbr/m7_prod/"
                                     "M7_production_dopri.csv"))
    parser.add_argument("--count", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261223)
    args = parser.parse_args()
    data = collect.load_shards(args.shards)
    sel = select(data, args.count, args.seed)
    print(f"selected {len(sel)} rays of {len(data['row_id'])}", flush=True)
    lines = []
    for j in sel:
        lam = float(data["wavelength_nm"][j])
        fp, fg = dispersion_factors(lam, True)
        vals = [int(data["row_id"][j]), *data["launch"][j], *data["direction"][j],
                fp, fg, *data["plane_center"][j], *data["plane_normal"][j], 0.0, 120000.0]
        lines.append(" ".join(format(float(v), ".17g") for v in vals))
    cp = subprocess.run([str(args.binary), str(args.spline)],
                        input="\n".join(lines) + "\n", text=True,
                        capture_output=True, check=True)
    dp = {int(r["row_id"]): r for r in csv.DictReader(io.StringIO(cp.stdout))}
    results = {key: collect.compute(data, key) for key in METHODS}
    rows = []
    for j in sel:
        rid = int(data["row_id"][j])
        r = dp[rid]
        status = r["status"]
        pos = np.array([float(r[k]) for k in ("x_m", "y_m", "z_m")])
        dirv = np.array([float(r[k]) for k in ("dx", "dy", "dz")])
        L = float(r["L_m"]); Lopt = float(r["Lopt_group_m"])
        hit = status == "hit"
        if hit:
            ref_impact = float(np.linalg.norm(pos - data["target"][j]))
            ref_direction = float(common.angle_deg(dirv, data["reference_direction"][j]))
            ref_L = float(L - data["reference_length_m"][j])
            ref_Lopt = float(Lopt - data["reference_optical_m"][j])
            sight = common.sight_zenith_deg(pos, dirv)
            ref_sight = float(sight - data["reference_sight_zenith_deg"][j])
            ap = common.aperture_radius(data["plane_center"][j], data["plane_x"][j],
                                        data["plane_y"][j], pos)
            ref_hit_match = int((ap <= float(data["radius_m"][j])) == bool(data["reference_hit"][j]))
        else:
            ref_impact = ref_direction = ref_L = ref_Lopt = ref_sight = np.nan
            ref_hit_match = -1
            sight = np.nan
        row = dict(row_id=rid, view_theta_deg=float(data["view_theta_deg"][j]),
                   height_m=float(data["height_m"][j]), branch=str(data["branch"][j]),
                   offset_m=float(data["offset_m"][j]),
                   wavelength_nm=float(data["wavelength_nm"][j]),
                   dp5_status=status, sphere_crossings=int(r["sphere_crossings"]),
                   steps=int(r["steps"]),
                   dp5_vs_reference_impact_m=ref_impact,
                   dp5_vs_reference_direction_deg=ref_direction,
                   dp5_vs_reference_path_m=ref_L,
                   dp5_vs_reference_optical_m=ref_Lopt,
                   dp5_vs_reference_sight_deg=ref_sight,
                   dp5_vs_reference_hit_match=ref_hit_match)
        for key in METHODS:
            m = results[key]
            answered = bool(m["answered"][j])
            row[f"{key}_status"] = int(m["status"][j])
            if hit and answered:
                row[f"{key}_impact_vs_dp5_m"] = float(np.linalg.norm(m["pos"][j] - pos))
                row[f"{key}_optical_vs_dp5_m"] = float(abs(m["Lopt"][j] - Lopt))
                row[f"{key}_direction_vs_dp5_deg"] = float(common.angle_deg(m["dir"][j], dirv))
                row[f"{key}_sight_vs_dp5_deg"] = float(abs(m["theta_sight"][j] - sight))
            else:
                row[f"{key}_impact_vs_dp5_m"] = np.nan
                row[f"{key}_optical_vs_dp5_m"] = np.nan
                row[f"{key}_direction_vs_dp5_deg"] = np.nan
                row[f"{key}_sight_vs_dp5_deg"] = np.nan
        rows.append(row)
    args.results.mkdir(parents=True, exist_ok=True)
    args.rows_output.parent.mkdir(parents=True, exist_ok=True)
    with args.rows_output.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    hit_rows = [r for r in rows if r["dp5_status"] == "hit"]
    summary = dict(
        rays=len(rows), dp5_hits=len(hit_rows),
        dp5_refusals=len(rows) - len(hit_rows),
        dp5_vs_reference_max_impact_m=float(np.nanmax(
            [abs(r["dp5_vs_reference_impact_m"]) for r in hit_rows], initial=0.0)),
        dp5_vs_reference_max_optical_m=float(np.nanmax(
            [abs(r["dp5_vs_reference_optical_m"]) for r in hit_rows], initial=0.0)),
        dp5_vs_reference_max_direction_deg=float(np.nanmax(
            [abs(r["dp5_vs_reference_direction_deg"]) for r in hit_rows], initial=0.0)),
        dp5_vs_reference_max_sight_deg=float(np.nanmax(
            [abs(r["dp5_vs_reference_sight_deg"]) for r in hit_rows], initial=0.0)),
        dp5_vs_reference_hit_mismatches=int(sum(r["dp5_vs_reference_hit_match"] == 0 for r in hit_rows)),
        sphere_crossings_gt1=int(sum(r["sphere_crossings"] > 1 for r in rows)),
    )
    for key in METHODS:
        vals = [r[f"{key}_optical_vs_dp5_m"] for r in hit_rows
                if np.isfinite(r[f"{key}_optical_vs_dp5_m"])]
        imp = [r[f"{key}_impact_vs_dp5_m"] for r in hit_rows
               if np.isfinite(r[f"{key}_impact_vs_dp5_m"])]
        summary[f"{key}_scored"] = len(vals)
        summary[f"{key}_over_3cm"] = int(sum(v > 0.03 for v in vals))
        summary[f"{key}_max_optical_m"] = float(max(vals)) if vals else np.nan
        summary[f"{key}_max_impact_m"] = float(max(imp)) if imp else np.nan
    with (args.results / "M7_production_dopri_summary.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summary), lineterminator="\n")
        writer.writeheader()
        writer.writerow(summary)
    print(summary, flush=True)


if __name__ == "__main__":
    main()
