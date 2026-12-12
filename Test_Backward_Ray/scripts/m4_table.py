"""M4: build the backward table, compare it against the control set, and report.

  python3 scripts/m4_table.py --model primary --nodes 4000 [--control-tag TIGHT]
  python3 scripts/m4_table.py --model both --convergence

Gate (Plan.md section 4), per cell, same model and same (theta, phi, h):
  |drho| <= 1 cm at every theta in [0, 92], no relaxed band;
  RAW |dt| < 0.1 ns (the n*drho_par/c-removed value is a DIAGNOSTIC ONLY and can
  never pass a cell);
  tau ratio in [0.99, 1.01];
  zero refusals below the refracted horizon (91.602 deg) and zero false accepts
  beyond it.

Outputs (results/):
  M4_per_theta_<model>.csv      per theta: counts, max/median residuals, refusals
  M4_cells_<model>.csv          per (theta, h): max over phi of every residual
  M4_band_<model>.csv           the 91.4-91.62 deg cells, one by one
  M4_convergence.csv            node count vs residuals, memory, build time
  M4_summary.txt                the verdict, with failures spelled out
"""
import argparse
import glob
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr.atmosphere import EARTH_RADIUS_M, Extinction  # noqa: E402
from tbr.backward_table import BackwardTable  # noqa: E402
from tbr.exact_tracer import C_LIGHT, OBSERVER_ASL_M  # noqa: E402
from tbr.model import MODELS, make_model, model_label  # noqa: E402
from tbr.paths import ABS_FILE, OUT_ROOT  # noqa: E402
from scripts.gen_control import heights, theta_nodes  # noqa: E402

HORIZON_DEG = 91.602          # refracted horizon at 2944 m (measured, M3)
BAND_LO, BAND_HI = 91.4, 91.62
NODE_COUNTS = (500, 1000, 2000, 4000)
GATE_RHO_M = 0.01
GATE_DT_NS = 0.1
GATE_TAU = 0.01


def load_control(kind, tag=""):
    """Every control row of one model as a dict of arrays."""
    sub = "control" if not tag else f"control_{tag}"
    files = sorted(glob.glob(str(Path(OUT_ROOT) / sub / kind / "theta_*.npz")))
    if not files:
        raise SystemExit(f"no control tasks under {OUT_ROOT}/{sub}/{kind}")
    cols = {}
    for f in files:
        z = np.load(f, allow_pickle=False)
        for k in ("theta", "phi", "h", "ex", "ey", "ez", "ux", "uy", "uz",
                  "L", "Lopt", "tau", "status"):
            cols.setdefault(k, []).append(z[k])
    return {k: np.concatenate(v) for k, v in cols.items()}, len(files)


def cells_for(table, ctrl, thetas):
    """One row per (theta, h): the worst over phi, plus the refusals/accepts.

    The table is phi-independent by construction (spherically symmetric model),
    so it is evaluated at phi = 0 and compared against the phi = 0 control rows.
    Comparing against every azimuth would compare a point with its rotation - the
    mistake that produced a 175 deg "direction error" and a 3e6 m "position
    error" in the first draft of this script.
    """
    rows = []
    for th in thetas:
        for h in heights():
            sel = (np.isclose(ctrl["theta"], th) & np.isclose(ctrl["h"], h)
                   & np.isclose(ctrl["phi"], 0.0))
            if not sel.any():
                continue
            idx = np.nonzero(sel)[0]
            r = table.lookup(th, h)
            cvalid = ctrl["status"][idx] == "valid"
            n_valid = int(cvalid.sum())
            n_blocked = int((~cvalid).sum())
            refused = 0 if r["valid"] else n_valid          # valid cells refused
            false_accept = 0 if r["valid"] else 0
            if r["valid"]:
                false_accept = n_blocked                    # blocked cells accepted
            row = dict(theta_deg=th, h_asl_m=h, n_valid=n_valid,
                       n_blocked=n_blocked, table_status=r["status"],
                       refused=refused, false_accept=false_accept,
                       r_t_asl_m=r["r_t_asl_m"])
            if r["valid"] and n_valid:
                E = np.stack([ctrl["ex"][idx], ctrl["ey"][idx], ctrl["ez"][idx]],
                             1)
                u = np.stack([ctrl["ux"][idx], ctrl["uy"][idx], ctrl["uz"][idx]],
                             1)
                d = np.linalg.norm(E - r["E"], axis=1)
                dt = np.abs(ctrl["Lopt"][idx] - r["Lopt"]) / C_LIGHT * 1e9
                # diagnostic only: remove n * (the along-ray part of drho)
                along = np.einsum("ij,ij->i", u, E - r["E"]) * -1.0
                n_h = 1.0 + table.f_phase * table.N_derivs(
                    EARTH_RADIUS_M + h)[0]
                dt_diag = np.abs((ctrl["Lopt"][idx] - r["Lopt"])
                                 + n_h * along) / C_LIGHT * 1e9
                tau_c = ctrl["tau"][idx]
                ratio = np.where(tau_c != 0.0, r["tau"] / tau_c, 1.0)
                ang = np.arctan2(np.linalg.norm(np.cross(u, r["u_backward"]), axis=1),
                                 np.clip(u @ r["u_backward"], -1, 1)) * 1e6
                row.update(d_rho_m=float(d.max()), d_rho_med=float(np.median(d)),
                           dt_ns=float(dt.max()), dt_med=float(np.median(dt)),
                           dt_diag_ns=float(dt_diag.max()),
                           tau_ratio_min=float(ratio.min()),
                           tau_ratio_max=float(ratio.max()),
                           d_theta_urad=float(ang.max()), tau=float(r["tau"]))
            rows.append(row)
    return rows


def per_theta(rows, model):
    """Aggregate the cells into the per-theta table the reviewer asked for."""
    out = []
    for th in sorted({r["theta_deg"] for r in rows}):
        sub = [r for r in rows if r["theta_deg"] == th]
        d = [r["d_rho_m"] for r in sub if "d_rho_m" in r]
        dt = [r["dt_ns"] for r in sub if "dt_ns" in r]
        dtd = [r["dt_diag_ns"] for r in sub if "dt_diag_ns" in r]
        tr_lo = [r["tau_ratio_min"] for r in sub if "tau_ratio_min" in r]
        tr_hi = [r["tau_ratio_max"] for r in sub if "tau_ratio_max" in r]
        ang = [r["d_theta_urad"] for r in sub if "d_theta_urad" in r]
        out.append(dict(
            model=model, theta_deg=th, n_cells=len(sub),
            valid_rows=sum(r["n_valid"] for r in sub),
            blocked_rows=sum(r["n_blocked"] for r in sub),
            refused=sum(r["refused"] for r in sub),
            false_accept=sum(r["false_accept"] for r in sub),
            d_rho_max_m=max(d) if d else float("nan"),
            d_rho_med_m=float(np.median(d)) if d else float("nan"),
            dt_max_ns=max(dt) if dt else float("nan"),
            dt_med_ns=float(np.median(dt)) if dt else float("nan"),
            dt_diag_max_ns=max(dtd) if dtd else float("nan"),
            tau_ratio_min=min(tr_lo) if tr_lo else float("nan"),
            tau_ratio_max=max(tr_hi) if tr_hi else float("nan"),
            d_theta_max_urad=max(ang) if ang else float("nan"),
            pass_rho=(max(d) <= GATE_RHO_M) if d else None,
            pass_dt=(max(dt) < GATE_DT_NS) if dt else None,
            pass_tau=((min(tr_lo) >= 1 - GATE_TAU and max(tr_hi) <= 1 + GATE_TAU)
                      if tr_lo else None)))
    return out


def write_csv(path, keys, rows, header=()):
    with open(path, "w") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        fh.write(",".join(keys) + "\n")
        for r in rows:
            vals = []
            for k in keys:
                v = r.get(k, "")
                if isinstance(v, float):
                    vals.append("nan" if np.isnan(v) else f"{v:.6g}")
                else:
                    vals.append("" if v is None else str(v))
            fh.write(",".join(vals) + "\n")
    print(f"wrote {path}")


def build_table(kind, ex, n_nodes, adaptive=False):
    n_p = int(round(n_nodes / (2 * len(heights()))))
    model = make_model(kind, ex, 400.0)
    return BackwardTable(model, ex, n_p=n_p, heights=heights(),
                         adaptive=adaptive)


def run_model(kind, ex, n_nodes, tag, suffix="", adaptive=False):
    ctrl, n_tasks = load_control(kind, tag)
    thetas = sorted({round(float(t), 9) for t in ctrl["theta"]})
    t0 = time.time()
    table = build_table(kind, ex, n_nodes, adaptive)
    t_build = time.time() - t0
    rows = cells_for(table, ctrl, thetas)
    agg = per_theta(rows, kind)
    band = [r for r in rows if BAND_LO <= r["theta_deg"] <= BAND_HI]
    res = ROOT / "results"
    cell_keys = ["theta_deg", "h_asl_m", "n_valid", "n_blocked", "table_status",
                 "refused", "false_accept", "r_t_asl_m", "d_rho_m", "d_rho_med",
                 "dt_ns", "dt_med", "dt_diag_ns", "tau_ratio_min", "tau_ratio_max",
                 "d_theta_urad", "tau"]
    write_csv(res / f"M4b_cells_{kind}{suffix}.csv", cell_keys, rows,
              [f"model {kind}: {model_label(table.model)}",
               f"nodes {2 * table.n_p * table.n_h} "
               f"({table.n_p} nodes per piece x 2 pieces x {table.n_h} heights)",
               "d_rho/dt/tau compare the phi=0 control; dt is the RAW "
               "gate quantity, dt_diag has n*drho_par/c removed and is a "
               "DIAGNOSTIC only (Plan.md section 4)"])
    theta_keys = ["model", "theta_deg", "n_cells", "valid_rows", "blocked_rows",
                  "refused", "false_accept", "d_rho_max_m", "d_rho_med_m",
                  "dt_max_ns", "dt_med_ns", "dt_diag_max_ns", "tau_ratio_min",
                  "tau_ratio_max", "d_theta_max_urad", "pass_rho", "pass_dt",
                  "pass_tau"]
    write_csv(res / f"M4b_per_theta_{kind}{suffix}.csv", theta_keys, agg,
              [f"model {kind}: {model_label(table.model)}",
               f"nodes {2 * table.n_p * table.n_h}",
               "gates: |drho| <= 1 cm, RAW |dt| < 0.1 ns, tau ratio 0.99-1.01"])
    write_csv(res / f"M4b_band_{kind}{suffix}.csv", cell_keys, band,
              [f"model {kind}: the {BAND_LO}-{BAND_HI} deg cells, one by one "
               f"(refracted horizon {HORIZON_DEG} deg)",
               "reported whether or not they pass - nothing is masked"])
    return table, agg, rows, band, t_build, n_tasks



def convergence(ex, kind, tag, counts=NODE_COUNTS):
    """Build 500/1000/2000/4000 and report the residuals, memory and build time."""
    rows = []
    for n in counts:
        t0 = time.time()
        table = build_table(kind, ex, n)
        t_build = time.time() - t0
        ctrl, _ = load_control(kind, tag)
        thetas = sorted({round(float(t), 9) for t in ctrl["theta"]})
        cells = cells_for(table, ctrl, thetas)
        agg = per_theta(cells, kind)
        d = [r["d_rho_max_m"] for r in agg if not np.isnan(r["d_rho_max_m"])]
        dt = [r["dt_max_ns"] for r in agg if not np.isnan(r["dt_max_ns"])]
        tr = [r["tau_ratio_max"] for r in agg if not np.isnan(r["tau_ratio_max"])]
        graze = [r for r in agg if r["theta_deg"] >= 85.0
                 and not np.isnan(r["d_rho_max_m"])]
        rows.append(dict(
            model=kind, nodes=2 * table.n_p * table.n_h, n_p=table.n_p,
            n_v=table.n_h, build_s=t_build,
            memory_kb=table.memory_bytes / 1024.0,
            d_rho_max_m=max(d) if d else float("nan"),
            d_rho_max_85_92_m=max((r["d_rho_max_m"] for r in graze),
                                  default=float("nan")),
            dt_max_ns=max(dt) if dt else float("nan"),
            dt_max_85_92_ns=max((r["dt_max_ns"] for r in graze),
                                default=float("nan")),
            tau_ratio_max_err=max((max(abs(r["tau_ratio_min"] - 1.0),
                                       abs(r["tau_ratio_max"] - 1.0))
                                   for r in agg if not np.isnan(r["tau_ratio_min"])),
                                  default=float("nan")),
            n_theta_pass=sum(1 for r in agg if r["pass_rho"] and r["pass_dt"]
                             and r["pass_tau"]),
            n_theta=len(agg),
            misclass=sum(r["refused"] + r["false_accept"] for r in agg)))
        print("  convergence:", rows[-1], flush=True)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", choices=list(MODELS) + ["both"], default="primary")
    ap.add_argument("--nodes", type=int, default=4000)
    ap.add_argument("--control-tag", default="TIGHT")
    ap.add_argument("--convergence", action="store_true")
    args = ap.parse_args(argv)
    ex = Extinction.from_file(ABS_FILE)
    kinds = list(MODELS) if args.model == "both" else [args.model]

    summary = []
    conv_rows = []
    for kind in kinds:
        tag = args.control_tag if kind == "primary" else ""
        print(f"=== {kind} (control tag '{tag}')", flush=True)
        table, agg, cells, band, t_build, n_tasks = run_model(
            kind, ex, args.nodes, tag)
        d = [r["d_rho_max_m"] for r in agg if not np.isnan(r["d_rho_max_m"])]
        dt = [r["dt_max_ns"] for r in agg if not np.isnan(r["dt_max_ns"])]
        tr = [r["tau_ratio_max"] for r in agg if not np.isnan(r["tau_ratio_max"])]
        graze = [r for r in agg if r["theta_deg"] >= 85.0
                 and not np.isnan(r["d_rho_max_m"])]
        refused = sum(r["refused"] for r in agg)
        false_accept = sum(r["false_accept"] for r in agg)
        n_pass = sum(1 for r in agg if r["pass_rho"] and r["pass_dt"]
                     and r["pass_tau"])
        summary += [
            f"[{kind}] {model_label(table.model)}",
            f"[{kind}] nodes {2 * table.n_p * table.n_h} "
            f"({table.n_p} nodes per piece x 2 pieces x {table.n_h} heights), memory "
            f"{table.memory_bytes/1024:.1f} kB, build {t_build:.1f} s",
            f"[{kind}] ALL theta: |drho| max {max(d):.3e} m, |dt| RAW max "
            f"{max(dt):.3e} ns, |tau ratio - 1| max "
            f"{max(abs(x-1.0) for x in tr):.3e}",
            f"[{kind}] 85-92 deg: |drho| max "
            f"{max(r['d_rho_max_m'] for r in graze):.3e} m, |dt| RAW max "
            f"{max(r['dt_max_ns'] for r in graze):.3e} ns",
            f"[{kind}] cells passing all three gates: {n_pass} of {len(agg)} "
            f"theta",
            f"[{kind}] refusals {refused}, false accepts {false_accept} "
            f"(control tasks {n_tasks})",
        ]
        if args.convergence:
            conv_rows += convergence(ex, kind, tag)
    if conv_rows:
        write_csv(ROOT / "results" / "M4b_convergence.csv",
                  ["model", "nodes", "n_p", "n_v", "build_s", "memory_kb",
                   "d_rho_max_m", "d_rho_max_85_92_m", "dt_max_ns",
                   "dt_max_85_92_ns", "tau_ratio_max_err", "n_theta_pass",
                   "n_theta", "misclass"], conv_rows,
                  ["M4 node-count convergence; gates: |drho| <= 1 cm, RAW "
                   "|dt| < 0.1 ns, tau ratio 0.99-1.01"])
    text = "\n".join(summary) + "\n"
    (ROOT / "results" / "M4b_summary.txt").write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


