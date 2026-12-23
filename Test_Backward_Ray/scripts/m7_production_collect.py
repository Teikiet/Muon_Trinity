#!/usr/bin/env python3
"""Aggregate the M7 production bench shards into committed totals and maps."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m7_production_common as common
from tbr.atmosphere import EARTH_RADIUS_M
from tbr.exact_tracer import C_LIGHT
from tbr.geometry import TelescopePlane

BENCH_METHODS = ("c8", "c8_10m", "m4_500", "m4_800", "m5")
CERT_METHODS = ("c8_cert", "m4_500_cert", "m4_800_cert")
COMPLETE_METHODS = ("c8_complete", "m4_500_complete", "m4_800_complete")
ALL_METHODS = BENCH_METHODS + CERT_METHODS + COMPLETE_METHODS
BRANCH_ID = {"direct": 0, "returning": 1, "down": 2, "below-returning": 3}


def load_shards(paths):
    parts = []
    for path in paths:
        with np.load(path) as z:
            parts.append({k: z[k] for k in z.files})
    data = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    order = np.argsort(data["row_id"], kind="stable")
    data = {k: v[order] for k, v in data.items()}
    return data


def _base(data, key):
    if key in BENCH_METHODS:
        return {f: data[f"{key}_{f}"] for f in
                ("status", "reason", "branch", "pos", "dir", "L", "Lopt", "tau",
                 "r_ap", "hit", "theta_sight", "kernel_ns", "dispatch_ns")}
    if key.endswith("_cert"):
        return {f: data[f"{key}_{f}"] for f in
                ("status", "pos", "dir", "L", "Lopt", "tau", "r_ap", "hit",
                 "theta_sight")} | {"kernel_ns": data[f"{key}_ns"],
                                    "dispatch_ns": np.nan, "branch": np.full(len(data["row_id"]), -1),
                                    "reason": np.full(len(data["row_id"]), -1)}
    raise KeyError(key)


def compute(data, key):
    n = len(data["row_id"])
    if key.endswith("_complete"):
        base = key[:-len("_complete")]
        m = _base(data, base)
        m5 = _base(data, "m5")
        fallback = m["status"] != 0
        take = ~fallback
        sel = lambda a, b: np.where(take if a.ndim == 1 else take[:, None], a, b)
        out = {f: sel(m[f], m5[f]) for f in
               ("status", "reason", "branch", "pos", "dir", "L", "Lopt", "tau",
                "r_ap", "hit", "theta_sight")}
        out["kernel_ns"] = sel(m["kernel_ns"], m5["kernel_ns"])
        out["dispatch_ns"] = m["dispatch_ns"]
        out["complete_ns"] = m["dispatch_ns"] + np.where(fallback, m5["kernel_ns"], 0.0)
        out["fallback"] = fallback
        out["is_complete"] = True
        out["base"] = base
    else:
        out = _base(data, key)
        if key.startswith("m5"):
            out["complete_ns"] = out["kernel_ns"]
        elif key.endswith("_cert"):
            out["complete_ns"] = out["kernel_ns"]
        else:
            out["complete_ns"] = out["dispatch_ns"]
        out["fallback"] = (out["status"] != 0) if (key in ("c8", "m4_500", "m4_800", "c8_10m")) else np.zeros(n, bool)
        out["is_complete"] = False
        out["base"] = key
    answered = out["status"] == 0
    pos = out["pos"]
    finite = np.isfinite(pos).all(axis=1)
    answered = answered & finite
    target = data["target"]
    impact = np.linalg.norm(pos - target, axis=1)
    direction = np.array([common.angle_deg(out["dir"][i], data["reference_direction"][i])
                          for i in range(n)])
    sight = np.abs(out["theta_sight"] - data["reference_sight_zenith_deg"])
    path = np.abs(out["L"] - data["reference_length_m"])
    optical = np.abs(out["Lopt"] - data["reference_optical_m"])
    tau = np.abs(out["tau"] - data["reference_tau"])
    hit = out["hit"].astype(bool)
    ref_hit = data["reference_hit"].astype(bool)
    out.update(
        answered=answered,
        impact=impact, direction=direction, sight=sight, path=path,
        optical=optical, tau=tau,
        aperture_disagreement=answered & (hit != ref_hit),
        false_hit=answered & hit & ~ref_hit,
        false_miss=answered & ~hit & ref_hit,
        wrong_crossing=answered & (impact > 1.0),
        over_3cm=answered & (optical > 0.03),
        over_1cm_impact=answered & (impact > 0.01),
        branch_match=answered & (out["branch"] ==
                                 np.array([BRANCH_ID.get(str(b), -1) for b in data["branch"]])),
    )
    return out


def reason_names(data, key, out):
    base = out["base"]
    names = []
    status = out["status"]
    reason = out["reason"]
    for i in range(len(status)):
        if status[i] == 0:
            names.append("answered")
        elif base.endswith("_cert"):
            names.append("base-refused" if status[i] == -1 else "continuation-refusal")
        elif base.startswith("m5"):
            names.append(("hit", "miss", "ambiguous")[int(status[i])] if 0 <= status[i] <= 2 else f"m5-{status[i]}")
        elif base.startswith("c8"):
            names.append(common.C8_STATUS.get(int(status[i]), f"c8-{status[i]}"))
        else:
            r = int(reason[i])
            if r <= 0:
                names.append(common.M4_STATUS.get(int(status[i]), f"m4-{status[i]}"))
            else:
                names.append(common.M4_REASON.get(r, f"m4-{r}"))
    return np.asarray(names)


def stats(values, mask):
    v = values[mask]
    v = v[np.isfinite(v)]
    if not len(v):
        return dict(median=np.nan, p95=np.nan, max=np.nan, mean=np.nan)
    return dict(median=float(np.median(v)), p95=float(np.percentile(v, 95)),
                max=float(np.max(v)), mean=float(np.mean(v)))


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summary_rows(data, results):
    rows = []
    n = len(data["row_id"])
    for key in ALL_METHODS:
        r = results[key]
        ans = r["answered"]
        names = reason_names(data, key, r)
        counts = {}
        for nm in names[~ans]:
            counts[nm] = counts.get(nm, 0) + 1
        o = stats(r["optical"], ans); imp = stats(r["impact"], ans)
        dirn = stats(r["direction"], ans); sg = stats(r["sight"], ans)
        pa = stats(r["path"], ans); tu = stats(r["tau"], ans)
        ker = stats(r["kernel_ns"], np.ones(n, bool))
        comp = stats(r["complete_ns"], np.ones(n, bool))
        rows.append(dict(
            method=key, photons=n, answered=int(ans.sum()), refused=int((~ans).sum()),
            refused_reasons=";".join(f"{k}:{v}" for k, v in sorted(counts.items())),
            wrong_crossings=int(r["wrong_crossing"].sum()),
            aperture_disagreements=int(r["aperture_disagreement"].sum()),
            false_hits=int(r["false_hit"].sum()), false_misses=int(r["false_miss"].sum()),
            over_3cm=int(r["over_3cm"].sum()),
            over_1cm_impact=int(r["over_1cm_impact"].sum()),
            branch_match=int(r["branch_match"].sum()),
            median_optical_m=o["median"], p95_optical_m=o["p95"], max_optical_m=o["max"],
            median_impact_m=imp["median"], p95_impact_m=imp["p95"], max_impact_m=imp["max"],
            median_direction_deg=dirn["median"], max_direction_deg=dirn["max"],
            median_sight_deg=sg["median"], max_sight_deg=sg["max"],
            median_path_m=pa["median"], max_path_m=pa["max"],
            median_tau=tu["median"], max_tau=tu["max"],
            median_kernel_ns=ker["median"], mean_kernel_ns=ker["mean"],
            median_complete_ns=comp["median"], mean_complete_ns=comp["mean"],
            fallback_share=float(np.mean(r["fallback"])) if n else 0.0))
    return rows


PAIRS = (("c8", "m4_500"), ("c8", "m4_800"), ("m4_500", "m4_800"),
         ("c8", "m5"), ("m4_500", "m5"), ("m4_800", "m5"),
         ("c8", "c8_cert"), ("m4_500", "m4_500_cert"), ("m4_800", "m4_800_cert"),
         ("c8_complete", "m4_500_complete"), ("c8_complete", "m4_800_complete"),
         ("m4_500_complete", "m4_800_complete"))


def paired_rows(data, results):
    rows = []
    for a, b in PAIRS:
        ra, rb = results[a], results[b]
        both = ra["answered"] & rb["answered"]
        a_only = ra["answered"] & ~rb["answered"]
        b_only = ~ra["answered"] & rb["answered"]
        neither = ~ra["answered"] & ~rb["answered"]
        ta = ra["complete_ns"][both] / rb["complete_ns"][both]
        ka = ra["kernel_ns"][both] / rb["kernel_ns"][both]
        rows.append(dict(
            method_a=a, method_b=b, both_answered=int(both.sum()),
            a_only=int(a_only.sum()), b_only=int(b_only.sum()), neither=int(neither.sum()),
            optical_wins_a=int(np.sum(both & (ra["optical"] < rb["optical"]))),
            impact_wins_a=int(np.sum(both & (ra["impact"] < rb["impact"]))),
            direction_wins_a=int(np.sum(both & (ra["direction"] < rb["direction"]))),
            sight_wins_a=int(np.sum(both & (ra["sight"] < rb["sight"]))),
            a_over_3cm=int(np.sum(ra["over_3cm"] & both)),
            b_over_3cm=int(np.sum(rb["over_3cm"] & both)),
            a_wrong_crossings=int(np.sum(ra["wrong_crossing"] & both)),
            b_wrong_crossings=int(np.sum(rb["wrong_crossing"] & both)),
            a_aperture_disagreements=int(np.sum(ra["aperture_disagreement"] & both)),
            b_aperture_disagreements=int(np.sum(rb["aperture_disagreement"] & both)),
            max_optical_a=float(np.max(ra["optical"][both], initial=0.0)),
            max_optical_b=float(np.max(rb["optical"][both], initial=0.0)),
            median_complete_ratio_ab=float(np.nanmedian(ta)) if both.any() else np.nan,
            median_kernel_ratio_ab=float(np.nanmedian(ka)) if both.any() else np.nan,
            fallback_share_a=float(np.mean(ra["fallback"])),
            fallback_share_b=float(np.mean(rb["fallback"]))))
    return rows


def geometry_labels(data):
    keys = ("view_theta_deg", "height_m", "branch", "offset_m", "wavelength_nm",
            "reference_length_m", "reference_aperture_radius_m", "radius_m")
    return [common.geometry({k: data[k][i] for k in keys})
            for i in range(len(data["row_id"]))]


def region_table(data, results, region_types, methods):
    labels = geometry_labels(data)
    rows = []
    for rtype in region_types:
        values = np.asarray([str(lab[rtype]) for lab in labels])
        for value in sorted(set(values)):
            mask = values == value
            for key in methods:
                r = results[key]
                ans = mask & r["answered"]
                o = stats(r["optical"], ans); imp = stats(r["impact"], ans)
                dirn = stats(r["direction"], ans); sg = stats(r["sight"], ans)
                rows.append(dict(
                    region_type=rtype, region_value=value, method=key,
                    photons=int(mask.sum()), answered=int(ans.sum()),
                    refused=int((mask & ~r["answered"]).sum()),
                    over_3cm=int(np.sum(mask & r["over_3cm"])),
                    wrong_crossings=int(np.sum(mask & r["wrong_crossing"])),
                    aperture_disagreements=int(np.sum(mask & r["aperture_disagreement"])),
                    branch_match=int(np.sum(mask & r["branch_match"])),
                    median_optical_m=o["median"], p95_optical_m=o["p95"], max_optical_m=o["max"],
                    median_impact_m=imp["median"], max_impact_m=imp["max"],
                    median_direction_deg=dirn["median"], max_direction_deg=dirn["max"],
                    median_sight_deg=sg["median"], max_sight_deg=sg["max"],
                    median_kernel_ns=float(np.nanmedian(r["kernel_ns"][mask])) if np.isfinite(r["kernel_ns"][mask]).any() else np.nan,
                    median_complete_ns=float(np.nanmedian(r["complete_ns"][mask])) if np.isfinite(r["complete_ns"][mask]).any() else np.nan,
                    fallback_share=float(np.mean(r["fallback"][mask])) if mask.any() else 0.0))
    return rows


CELL_METHODS = ("c8", "m4_500", "m4_800", "m5", "c8_cert", "m4_500_cert",
                "m4_800_cert", "c8_complete", "m4_500_complete", "m4_800_complete")
PROD_BEST = {"c8_complete": "c8", "m4_500_complete": "m4_500",
             "m4_800_complete": "m4_800", "m5": "m5"}


def cell_table(data, results, angles, heights):
    theta_index = data["theta_index"].astype(int)
    height_index = np.searchsorted(heights, data["height_m"]).astype(int)
    cell = height_index * len(angles) + theta_index
    rows = []
    for k in np.unique(cell):
        mask = cell == k
        row = dict(cell=int(k), theta_index=int(theta_index[mask][0]),
                   height_index=int(height_index[mask][0]),
                   theta_deg=float(angles[theta_index[mask][0]]),
                   height_m=float(heights[height_index[mask][0]]),
                   photons=int(mask.sum()))
        clear_methods, times = [], {}
        for key in CELL_METHODS:
            r = results[key]
            ans = mask & r["answered"]
            clears = bool(ans.sum() == mask.sum() and
                          not np.any(r["over_3cm"] & mask) and
                          not np.any(r["aperture_disagreement"] & mask) and
                          not np.any(r["wrong_crossing"] & mask))
            row[f"{key}_answered"] = int(ans.sum())
            row[f"{key}_over_3cm"] = int(np.sum(mask & r["over_3cm"]))
            row[f"{key}_wrong"] = int(np.sum(mask & r["wrong_crossing"]))
            row[f"{key}_aperture"] = int(np.sum(mask & r["aperture_disagreement"]))
            row[f"{key}_clears"] = int(clears)
            row[f"{key}_max_optical_m"] = float(np.max(r["optical"][ans], initial=np.nan))
            row[f"{key}_median_complete_ns"] = float(np.nanmedian(r["complete_ns"][mask])) if np.isfinite(r["complete_ns"][mask]).any() else np.nan
            row[f"{key}_fallback_share"] = float(np.mean(r["fallback"][mask]))
            if clears:
                clear_methods.append(key)
                if key in PROD_BEST:
                    times[PROD_BEST[key]] = row[f"{key}_median_complete_ns"]
        row["clear_methods"] = ";".join(clear_methods)
        row["best_method"] = min(times, key=times.get) if times else "none"
        rows.append(row)
    return rows


def refusal_table(data, results, region_types):
    labels = geometry_labels(data)
    rows = []
    for key in ("c8", "m4_500", "m4_800", "m5"):
        r = results[key]
        names = reason_names(data, key, r)
        for rtype in region_types:
            values = np.asarray([str(lab[rtype]) for lab in labels])
            for value in sorted(set(values)):
                mask = (values == value) & ~r["answered"]
                counts = {}
                for nm in names[mask]:
                    counts[nm] = counts.get(nm, 0) + 1
                if counts:
                    rows.append(dict(method=key, region_type=rtype, region_value=value,
                                     refused=int(mask.sum()),
                                     reasons=";".join(f"{k}:{v}" for k, v in sorted(counts.items()))))
    return rows


def convergence_table(data, results):
    a, b = results["c8_10m"], results["c8"]
    both = a["answered"] & b["answered"]
    return [dict(
        comparison="c8_10m_vs_c8_1m", photons=len(data["row_id"]),
        answered_10m=int(a["answered"].sum()), answered_1m=int(b["answered"].sum()),
        both_answered=int(both.sum()),
        status_changes=int(np.sum(a["answered"] != b["answered"])),
        over_3cm_10m=int(a["over_3cm"].sum()), over_3cm_1m=int(b["over_3cm"].sum()),
        wrong_10m=int(a["wrong_crossing"].sum()), wrong_1m=int(b["wrong_crossing"].sum()),
        max_dimpact_m=float(np.max(np.abs(a["impact"] - b["impact"])[both], initial=0.0)),
        max_doptical_m=float(np.max(np.abs(a["optical"] - b["optical"])[both], initial=0.0)),
        median_dimpact_m=float(np.median(np.abs(a["impact"] - b["impact"])[both])) if both.any() else np.nan,
        median_doptical_m=float(np.median(np.abs(a["optical"] - b["optical"])[both])) if both.any() else np.nan,
        max_ddirection_deg=float(np.max(np.abs(a["direction"] - b["direction"])[both], initial=0.0)),
    )]


def replay_table(data, archive_path):
    with np.load(archive_path) as z:
        a = {k: z[k] for k in z.files}
    ids = data["row_id"].astype(int)
    row = dict(rows=len(ids), archive_rows=len(a["reference_hit"]),
               row_ids_are_archive_indices=int(np.array_equal(ids, np.arange(len(ids)))),
               reference_hit_matches=int(np.sum(data["reference_hit"] == a["reference_hit"][ids])),
               reference_hit_mismatches=int(np.sum(data["reference_hit"] != a["reference_hit"][ids])))
    m5 = compute(data, "m5")
    tau_pred = data["m5_tau"]
    tau_ref = data["reference_tau"]
    rec = np.column_stack((
        m5["impact"], m5["direction"], m5["path"],
        m5["optical"] * 1e9 / C_LIGHT,
        100.0 * np.abs(np.expm1(-tau_pred) - np.expm1(-tau_ref)),
        np.abs(tau_pred - tau_ref) / np.maximum(tau_ref, np.finfo(float).tiny),
    ))
    err = a["m5_error"][ids]
    names = ("impact_m", "direction_deg", "path_m", "time_ns", "absorption_pp", "tau_relative")
    row["archive_m5_answered"] = int(np.sum(a["m5_status"][ids] == "hit"))
    row["new_m5_answered"] = int(m5["answered"].sum())
    for j, nm in enumerate(names):
        d = np.abs(rec[:, j] - err[:, j])
        d = d[np.isfinite(d)]
        row[f"max_abs_diff_{nm}"] = float(np.max(d, initial=0.0))
        row[f"median_abs_diff_{nm}"] = float(np.median(d)) if len(d) else np.nan
    return [row]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", type=Path, nargs="+", required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    data = load_shards(args.shards)
    print(f"loaded {len(data['row_id'])} rays from {len(args.shards)} shards", flush=True)
    with np.load(args.archive) as z:
        n_archive = len(z["reference_hit"])
    if len(data["row_id"]) != n_archive or not np.array_equal(data["row_id"].astype(int),
                                                              np.arange(n_archive)):
        raise RuntimeError("shards do not cover the detector-plane rows exactly once")
    results = {key: compute(data, key) for key in ALL_METHODS}
    with np.load(args.archive) as z:
        angles = np.asarray(z["theta_deg"], float)
        heights = np.asarray(z["height_m"], float)
    region_types = ("zenith_bin", "source", "branch", "height_bin", "offset",
                    "wavelength", "path_bin", "near_rim")
    write_csv(args.results / "M7_production_summary.csv", summary_rows(data, results))
    write_csv(args.results / "M7_production_paired.csv", paired_rows(data, results))
    write_csv(args.results / "M7_production_regions.csv",
              region_table(data, results, region_types, ALL_METHODS))
    write_csv(args.results / "M7_production_cells.csv",
              cell_table(data, results, angles, heights))
    write_csv(args.results / "M7_production_refusals.csv",
              refusal_table(data, results, ("zenith_bin", "source", "branch", "height_bin")))
    write_csv(args.results / "M7_production_convergence.csv",
              convergence_table(data, results))
    write_csv(args.results / "M7_production_replay.csv", replay_table(data, args.archive))
    for row in summary_rows(data, results):
        print(row, flush=True)


if __name__ == "__main__":
    main()




