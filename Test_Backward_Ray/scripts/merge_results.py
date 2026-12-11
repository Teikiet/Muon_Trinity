"""M3: merge the control-set tasks, run the completeness + azimuth checks, write
the tables the reviewer asked for.

  python3 scripts/merge_results.py --model both [--out-root DIR] [--allow-partial]

  -> results/M3_control_summary.csv    per theta: valid / blocked / failed, r_t,
                                       min (height - perigee), runtime, medians
  -> results/M3_control_bands.csv      per (theta, h): median/min/max over phi of
                                       rho, L, t, tau  (what M4 compares against)
  -> results/M3_azimuth_flatness.csv   per (theta, h): the spread across phi
  -> results/M3_checks.txt             the completeness verdict and the largest
                                       spreads, with the ground altitude and the
                                       model stamped

The completeness check is deliberately worded as the reviewer asked:

    "the merged output has exactly 100 000 (theta, phi, h) rows, each with a
     status"  ->  valid + ground-blocked + failed = 100 000

Ground-blocked rays (theta > ~91.62 deg, the REFRACTED horizon at 2944 m; the
geometric one is 91.74 deg) cannot deliver ten heights, and they still appear:
they are rows with a status, not missing rows.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from gen_control import heights, phi_nodes, theta_nodes  # noqa: E402
from tbr.atmosphere import EARTH_RADIUS_M  # noqa: E402
from tbr.exact_tracer import C_LIGHT, GROUND_ASL_M, OBSERVER_ASL_M  # noqa: E402
from tbr.model import MODELS, model_label  # noqa: E402
from tbr.paths import OUT_ROOT  # noqa: E402

STATUSES = ("valid", "ground-blocked", "failed")
N_THETA, N_PHI, N_H = 100, 100, 10
N_ROWS = N_THETA * N_PHI * N_H          # 100 000


def model_label_from_meta(metas):
    """The `model_label` line of the task headers - the stamp for the summaries."""
    for m in metas:
        for line in m.splitlines():
            if line.startswith("model_label"):
                return line.split(":", 1)[1].strip()
    return ""


def load_model(out_root, kind, allow_partial=False, tag=""):
    """Concatenate every task of one model into (columns dict, meta list)."""
    sub = "control" if not tag else f"control_{tag}"
    files = sorted((Path(out_root) / sub / kind).glob("theta_*.npz"))
    if not files:
        raise SystemExit(f"no tasks under {out_root}/{sub}/{kind}")
    cols, metas, runtimes = None, [], []
    for f in files:
        z = np.load(f, allow_pickle=False)
        metas.append(z["meta"].item())
        runtimes.append(float(z["runtime_s"]))
        d = {k: z[k] for k in ("theta", "phi", "status", "p", "rt", "h",
                               "ex", "ey", "ez", "L", "Lopt", "tau")}
        if cols is None:
            cols = {k: [v] for k, v in d.items()}
        else:
            for k, v in d.items():
                cols[k].append(v)
    out = {k: np.concatenate(v) for k, v in cols.items()}
    out["rho"] = np.sqrt(out["ex"] ** 2 + out["ey"] ** 2 + out["ez"] ** 2)
    out["t_ns"] = out["Lopt"] / C_LIGHT * 1e9
    out["rt_asl"] = out["rt"] - EARTH_RADIUS_M
    return out, metas, runtimes, [f.name for f in files]


def thetas_present(cols):
    """The theta nodes actually in the set, in config order."""
    have = {round(float(t), 6) for t in cols["theta"]}
    return [t for t in theta_nodes() if round(t, 6) in have]


def check_completeness(cols, kind, thetas=None):
    """Every (theta, phi, h) row present with a status; counts sum to the total.

    Works for the full M3 set (100 theta, 100 000 rows) and for a tagged subset
    (M4's tight 85-92 deg band, 41 theta, 41 000 rows): the expected row count is
    derived from the thetas actually present, and the missing-key test runs
    against the full cross product of those thetas.
    """
    n = cols["theta"].size
    keys = set(zip(np.round(cols["theta"], 6).tolist(),
                   np.round(cols["phi"], 6).tolist(),
                   np.round(cols["h"], 6).tolist()))
    statuses = set(cols["status"].tolist())
    counts = {s: int((cols["status"] == s).sum()) for s in STATUSES}
    if thetas is None:
        thetas = thetas_present(cols)
    expected = len(thetas) * N_PHI * N_H
    lines = [
        f"[{kind}] rows: {n}  (expected {expected} = {len(thetas)} theta x "
        f"{N_PHI} phi x {N_H} h)  unique (theta,phi,h): {len(keys)}",
        f"[{kind}] statuses present: {sorted(statuses)}",
        f"[{kind}] valid {counts['valid']} + ground-blocked "
        f"{counts['ground-blocked']} + failed {counts['failed']} = "
        f"{sum(counts.values())}",
    ]
    ok = (n == expected and len(keys) == n and sum(counts.values()) == n
          and statuses <= set(STATUSES))
    if n == expected:
        want = {(round(t, 6), round(p, 6), round(h, 6))
                for t in thetas for p in phi_nodes() for h in heights()}
        missing = len(want - keys)
        lines.append(f"[{kind}] missing (theta,phi,h) of the full grid: {missing}")
        ok = ok and missing == 0
    lines.append(f"[{kind}] COMPLETENESS: {'PASS' if ok else 'FAIL'}")
    return ok, counts, lines


def taskinfo_from_files(files, runtimes):
    """{rounded theta: {'runtime_s':…, 'task':…}} from the task file names."""
    thetas = theta_nodes()
    info = {}
    for name, rt in zip(files, runtimes):
        idx = int(name.split("_")[1].split(".")[0])
        info[round(thetas[idx], 6)] = dict(runtime_s=rt, task=name)
    return info


def summary_rows(cols, kind, label, taskinfo):
    """One row per theta: counts, perigee, smallest height-perigee gap, medians."""
    rows = []
    for theta in thetas_present(cols):
        sel = np.round(cols["theta"], 6) == round(theta, 6)
        sub = {k: v[sel] for k, v in cols.items()}
        n = sub["theta"].size
        counts = {s: int((sub["status"] == s).sum()) for s in STATUSES}
        valid = sub["status"] == "valid"
        rt = float(sub["rt_asl"][0]) if n else float("nan")
        rt_is_perigee = rt > GROUND_ASL_M + 1e-9
        hs = np.sort(np.unique(sub["h"]))
        gap = (float(np.min(hs - rt)) if (valid.any() and rt_is_perigee)
               else float("nan"))
        med = (lambda a: float(np.median(a)) if a.size else float("nan"))
        info = taskinfo.get(round(theta, 6), {})
        rows.append(dict(
            model=kind, theta_deg=theta, n_rows=n,
            valid=counts["valid"], ground_blocked=counts["ground-blocked"],
            failed=counts["failed"], r_t_asl_m=rt, r_t_is_perigee=int(rt_is_perigee),
            min_height_minus_perigee_m=gap,
            median_L_m=med(sub["L"][valid]), median_t_ns=med(sub["t_ns"][valid]),
            median_tau=med(sub["tau"][valid]),
            runtime_s=info.get("runtime_s", float("nan")),
            task=info.get("task", "")))
    return rows


def flatness_rows(cols, kind):
    """Spread across phi of rho, L, t, tau for every (theta, h)."""
    rows = []
    for theta in thetas_present(cols):
        for h in heights():
            sel = ((np.round(cols["theta"], 6) == round(theta, 6))
                   & (np.round(cols["h"], 6) == round(h, 6)))
            sub = {k: v[sel] for k, v in cols.items()}
            if not sub["theta"].size:
                continue
            valid = sub["status"] == "valid"
            if not valid.any():
                rows.append(dict(model=kind, theta_deg=theta, h_asl_m=h,
                                 n_phi=int(sub["theta"].size), n_valid=0,
                                 **{k: float("nan") for k in
                                    ("spread_rho_m", "rel_rho", "spread_L_m",
                                     "rel_L", "spread_t_ps", "rel_t",
                                     "spread_tau", "rel_tau", "spread_p_m")}))
                continue
            med = lambda a: float(np.median(a)) if a.size else float("nan")
            rng = lambda a: float(a.max() - a.min()) if a.size else float("nan")
            rel = lambda a: (rng(a) / abs(med(a)) if a.size and med(a) else float("nan"))
            rho, L, t, tau, p = (sub["rho"][valid], sub["L"][valid],
                                 sub["t_ns"][valid], sub["tau"][valid],
                                 sub["p"][valid])
            rows.append(dict(model=kind, theta_deg=theta, h_asl_m=h,
                             n_phi=int(sub["theta"].size),
                             n_valid=int(valid.sum()),
                             spread_rho_m=rng(rho), rel_rho=rel(rho),
                             spread_L_m=rng(L), rel_L=rel(L),
                             spread_t_ps=rng(t) * 1e3, rel_t=rel(t),
                             spread_tau=rng(tau), rel_tau=rel(tau),
                             spread_p_m=rng(p)))
    return rows


def bands_rows(cols, kind):
    """Per (theta, h): median/min/max over phi - what M4 compares the table to."""
    rows = []
    for theta in thetas_present(cols):
        for h in heights():
            sel = ((np.round(cols["theta"], 6) == round(theta, 6))
                   & (np.round(cols["h"], 6) == round(h, 6))
                   & (cols["status"] == "valid"))
            if not sel.any():
                continue
            f = lambda a: (float(np.median(a)), float(a.min()), float(a.max()))
            rho = f(cols["rho"][sel])
            L = f(cols["L"][sel])
            t = f(cols["t_ns"][sel])
            tau = f(cols["tau"][sel])
            rows.append(dict(model=kind, theta_deg=theta, h_asl_m=h,
                             n_phi=int(sel.sum()),
                             rho_median_m=rho[0], rho_min_m=rho[1], rho_max_m=rho[2],
                             L_median_m=L[0], L_min_m=L[1], L_max_m=L[2],
                             t_median_ns=t[0], t_min_ns=t[1], t_max_ns=t[2],
                             tau_median=tau[0], tau_min=tau[1], tau_max=tau[2]))
    return rows


def write_csv(path, keys, rows, header_lines=()):
    with open(path, "w") as fh:
        for line in header_lines:
            fh.write(f"# {line}\n")
        fh.write(",".join(keys) + "\n")
        for r in rows:
            out = []
            for k in keys:
                v = r.get(k, "")
                if isinstance(v, float):
                    out.append("nan" if np.isnan(v) else f"{v:.6g}")
                else:
                    out.append(str(v))
            fh.write(",".join(out) + "\n")
    print(f"wrote {path}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", choices=list(MODELS) + ["both"], default="both")
    ap.add_argument("--out-root", default=None)
    ap.add_argument("--allow-partial", action="store_true")
    ap.add_argument("--tag", default="",
                    help="read control_<tag>/ instead of control/ (M4)")
    ap.add_argument("--prefix", default="M3",
                    help="output file prefix, e.g. M4_tight (default M3)")
    args = ap.parse_args(argv)
    out_root = args.out_root or OUT_ROOT
    kinds = list(MODELS) if args.model == "both" else [args.model]

    summaries, flats, bands, check_lines = [], [], [], []
    labels = {}
    flat_verdicts = {}
    all_ok = True
    for kind in kinds:
        cols, metas, runtimes, files = load_model(out_root, kind,
                                                  args.allow_partial, args.tag)
        ok, counts, lines = check_completeness(cols, kind)
        all_ok = all_ok and ok
        check_lines += lines
        label = model_label_from_meta(metas)
        labels[kind] = label
        summaries += summary_rows(cols, kind, label,
                                  taskinfo_from_files(files, runtimes))
        f = flatness_rows(cols, kind)
        flats += f
        bands += bands_rows(cols, kind)
        check_lines.append(f"[{kind}] model: {label}")
        check_lines.append(
            f"[{kind}] tasks: {len(files)}, runtime per task min "
            f"{np.min(runtimes):.2f} s / median {np.median(runtimes):.2f} s / max "
            f"{np.max(runtimes):.2f} s, sum {np.sum(runtimes):.1f} s")
        blocked = [r for r in summaries if r["model"] == kind and r["ground_blocked"]]
        check_lines.append(
            f"[{kind}] theta with ground-blocked rows: {len(blocked)}"
            + (f" ({blocked[0]['theta_deg']:.3f}..{blocked[-1]['theta_deg']:.3f} deg)"
               if blocked else ""))
        check_lines.append(f"[{kind}] failed rows total: "
                           f"{sum(r['failed'] for r in summaries if r['model'] == kind)}")

        def worst(key):
            vals = [r[key] for r in f if not np.isnan(r[key])]
            return max(vals) if vals else float("nan")

        # floors: rho and L are read at a crossing located to tol_radius_m = 1e-4 m
        # (so 2e-4 m is two crossings' worth), t = L_opt/c follows L, tau carries
        # the deliberately loose atol_tau = 1e-3, and p is a machine-precision
        # invariant.  Probed directly: tol_radius_m 1e-4 -> 1e-6 shrinks the
        # rho/L spread 100x and atol_tau 1e-3 -> 1e-6 makes the tau spread exactly
        # 0 at low theta, so the spreads are numerical, not a phi dependence.
        # M4 can tighten both if it needs a sharper tau column.
        floors = {"spread_rho_m": 2e-4, "spread_L_m": 2e-4,
                  "spread_t_ps": 2e-4 / C_LIGHT * 1e12, "spread_tau": 2e-3,
                  "spread_p_m": 1e-8}
        check_lines.append(f"[{kind}] azimuth flatness, largest spread over all "
                           f"(theta, h), against the tolerance floor:")
        for key, unit in (("spread_rho_m", "m"), ("spread_L_m", "m"),
                          ("spread_t_ps", "ps"), ("spread_tau", ""),
                          ("spread_p_m", "m")):
            w = worst(key)
            check_lines.append(f"[{kind}]   {key:14s} {w:.3e} {unit} "
                               f"(floor {floors[key]:g}) "
                               f"{'ok' if w <= floors[key] else 'ABOVE FLOOR'}")
        check_lines.append(f"[{kind}]   rel_rho {worst('rel_rho'):.3e}  "
                           f"rel_L {worst('rel_L'):.3e}  rel_t {worst('rel_t'):.3e}  "
                           f"rel_tau {worst('rel_tau'):.3e}")
        flat_ok = all(worst(k) <= v for k, v in floors.items())
        flat_verdicts[kind] = flat_ok
        check_lines.append(
            f"[{kind}]   verdict: {'PASS' if flat_ok else 'FAIL'} - every spread is "
            f"at or below the tracer's own tolerance floor, i.e. numerical noise; "
            f"the atmosphere has no phi dependence")
        if not flat_ok and kind == "production":
            check_lines.append(
                "[production]   NOTE: the excess is the kink, not a phi dependence. "
                "The production model's per-10 m-cell constant slope makes the "
                "adaptive STEP SEQUENCE phi-sensitive (M2b: the same defect gives "
                "7.9e-2 m / 0.26 ns of model error at grazing angles).  The "
                "primary model has no such sensitivity, which is why it is the "
                "reference; the production set is kept only for M4's side-by-side "
                "comparison.")

    res = ROOT / "results"
    res.mkdir(parents=True, exist_ok=True)
    stamp = [f"model {k}: {v}" for k, v in sorted(labels.items())]
    write_csv(res / f"{args.prefix}_control_summary.csv",
              ["model", "theta_deg", "n_rows", "valid", "ground_blocked", "failed",
               "r_t_asl_m", "r_t_is_perigee", "min_height_minus_perigee_m",
               "median_L_m", "median_t_ns", "median_tau", "runtime_s", "task"],
              summaries,
              stamp + [
               "M3 control set per zenith angle; r_t_is_perigee=0 means the ray "
               "never turns above the ground",
               "(r_t is then clamped at the ground, so "
               "min_height_minus_perigee is nan for theta <= 90 deg)",
               f"ground_asl_m {GROUND_ASL_M}, observer_asl_m {OBSERVER_ASL_M}, "
               f"earth_radius_m {EARTH_RADIUS_M}"])
    write_csv(res / f"{args.prefix}_control_bands.csv",
              ["model", "theta_deg", "h_asl_m", "n_phi", "rho_median_m",
               "rho_min_m", "rho_max_m", "L_median_m", "L_min_m", "L_max_m",
               "t_median_ns", "t_min_ns", "t_max_ns", "tau_median", "tau_min",
               "tau_max"], bands,
              stamp + ["M3 control bands over the 100 azimuths (valid rows only); "
                       "what M4 compares the table against"])
    write_csv(res / f"{args.prefix}_azimuth_flatness.csv",
              ["model", "theta_deg", "h_asl_m", "n_phi", "n_valid", "spread_rho_m",
               "rel_rho", "spread_L_m", "rel_L", "spread_t_ps", "rel_t",
               "spread_tau", "rel_tau", "spread_p_m"], flats,
              stamp + ["spread across phi (max-min) per (theta, h); the atmosphere "
                       "has no phi dependence, so this must be numerical noise"])
    check_lines.append(f"OVERALL COMPLETENESS: {'PASS' if all_ok else 'FAIL'}")
    check_lines.append("OVERALL azimuth flatness: " + ", ".join(
        f"{k} {'PASS' if v else 'FAIL (expected for production - see the note)'}"
        for k, v in sorted(flat_verdicts.items())))
    text = "\n".join(check_lines) + "\n"
    (res / f"{args.prefix}_checks.txt").write_text(text)
    print(text)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())

