"""Plot the historical M4 lookup with known arrival angle against C8.

M4 was given the recorded sight angle/branch in this comparison; it is not the
launch-only production comparison (see scripts/m7_production_plots.py).
"""
import argparse
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.m5b_plot_map import _namespace
from scripts.telescope_hybrid_maps import _edges

STATUS_NAMES = {
    0: "answered", 1: "invalid table", 2: "invalid input", 3: "emission below table",
    4: "above table", 5: "upgoing", 6: "beyond critical", 7: "dispersion out of range",
    8: "grazing", 20: "parallel to plane", 21: "plane continuation failed",
    23: "M4 lookup unavailable",
}


def read(path):
    with np.load(path) as archive:
        return {key: archive[key] for key in archive.files}


def write(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cell_index(x, y, xe, ye):
    inside = (x>=xe[0]) & (x<=xe[-1]) & (y>=ye[0]) & (y<=ye[-1])
    i = np.clip(np.searchsorted(xe, x, side="right")-1, 0, len(xe)-2)
    j = np.clip(np.searchsorted(ye, y, side="right")-1, 0, len(ye)-2)
    return np.where(inside, j*(len(xe)-1)+i, -1)


def compare(dataset, error, status, runtime, cells, xe, ye, metrics, reduce_error, plot_dir,
            result_dir, decorate, aperture=None, labels=None,
            ratio_note="ratio <1 favors C8", make_extra=True,
            prefix="M4 lookup with known arrival angle · "):
    dims = (len(ye)-1, len(xe)-1)
    answered = status == 0
    if aperture is None:
        aperture = np.ones_like(answered)
    valid = answered & np.isfinite(error[:, :, 0])
    opt = error[:, :, metrics.index("optical_m")]
    strict = valid & (opt <= .03)
    timed = valid.all(axis=1) & np.isfinite(runtime).all(axis=1) & (runtime > 0).all(axis=1)
    all_maps = np.full((len(metrics), 3, *dims), np.nan)
    times = np.full((3, *dims), np.nan)
    coverage = np.full((3, *dims), np.nan)
    routing = np.full(dims, np.nan)
    rows = []
    for k in np.unique(cells[cells>=0]):
        key = np.unravel_index(k, dims)
        j, i = key
        mask = cells == k
        n = int(mask.sum())
        m = valid[mask]
        kval = int(np.sum(m[:, 0] & m[:, 1]))
        timing = mask & timed
        coverage[(0, *key)], coverage[(1, *key)] = m.mean(axis=0)
        coverage[(2, *key)] = kval / n
        qualified = (strict[mask] & aperture[mask]).all(axis=0)
        # 0 neither clears the cell. 1 or 2 only one clears it. If both clear
        # it, compare warm paired times on the entire cell where available.
        code = int(qualified[0]) + 2*int(qualified[1])
        if code == 3 and timing.sum() == n:
            code = 4 if np.median(runtime[timing, 0]/runtime[timing, 1])<1 else 5
        routing[key] = code
        row = dict(x_lo=xe[i], x_hi=xe[i+1], y_lo=ye[j], y_hi=ye[j+1], photons=n,
                   c8_answers=int(m[:,0].sum()), m4_answers=int(m[:,1].sum()), paired=kval,
                   c8_optical_fail=int(np.sum(valid[mask,0] & ~strict[mask,0])),
                   m4_optical_fail=int(np.sum(valid[mask,1] & ~strict[mask,1])),
                   c8_clears_cell=int(qualified[0]), m4_clears_cell=int(qualified[1]),
                   timed=int(timing.sum()))
        for k_metric, name in enumerate(metrics):
            a, b = error[mask, :, k_metric].T
            finite_a, finite_b = np.isfinite(a), np.isfinite(b)
            paired = finite_a & finite_b
            av = reduce_error(a[finite_a]) if finite_a.any() else np.nan
            bv = reduce_error(b[finite_b]) if finite_b.any() else np.nan
            ratio = np.nan
            if paired.any():
                left, right = reduce_error(a[paired]), reduce_error(b[paired])
                if left or right:
                    ratio = max(left, 1e-16)/max(right, 1e-16)
                row[f"{name}_paired_c8_wins"] = int(np.count_nonzero(a[paired] < b[paired]))
            else:
                row[f"{name}_paired_c8_wins"] = 0
            all_maps[k_metric, :, j, i] = [av, bv, ratio]
            row.update({f"c8_{name}":av, f"m4_{name}":bv, f"c8_over_m4_{name}":ratio})
        if timing.any():
            ts = runtime[timing]/1000
            times[:,j,i] = [*np.median(ts, axis=0), np.median(ts[:,0]/ts[:,1])]
        row.update(c8_us=times[0,j,i], m4_us=times[1,j,i], c8_over_m4_time=times[2,j,i])
        rows.append(row)
    write(result_dir/f"M7_C8_M4_{dataset}_cells.csv", rows)
    for i, metric in enumerate(metrics):
        if metric == "time_ns":
            title = "Arrival time error (ns)"
        else:
            title = {"impact_m":"Plane impact error (m)", "direction_deg":"Arrival direction error (degrees)",
                     "direction_urad":"Arrival direction error (µrad)", "path_m":"Geometric path error (m)", "optical_m":"Optical path error (m)",
                     "absorption_pp":"Absorption probability error (percentage points)",
                     "tau_relative":"Relative optical depth error"}[metric]
        note = "Mean absolute error per cell" if reduce_error is np.mean else "Maximum absolute error per cell"
        if metric in ("absorption_pp", "tau_relative"):
            note += " · C8 ray table supplies no optical depth"
        image(plot_dir/f"{dataset}_{metric}.png", all_maps[i], xe, ye, decorate, title, note,
              ratio=True, gate=.03 if metric=="optical_m" else None, labels=labels,
              ratio_note=ratio_note, prefix=prefix)
    if make_extra:
        image(plot_dir/f"{dataset}_runtime.png", times, xe, ye, decorate, "Warm C++ runtime (µs per ray)",
              "Paired scalar lookup + straight plane projection · table builds excluded", ratio=True,
              prefix=prefix)
        image(plot_dir/f"{dataset}_coverage.png", coverage, xe, ye, decorate, "Photon coverage",
              "Fraction of tested photons answered in each cell", fraction=True, prefix=prefix)
        image(plot_dir/f"{dataset}_routing.png", routing[None], xe, ye, decorate, "Strict optical-path coverage by region",
              "A method clears a cell only if it answers every row and every error is ≤3 cm",
              categorical=True, prefix=prefix)
    return rows, valid, timed


def image(path, data, xe, ye, decorate, title, note, ratio=False, fraction=False,
          gate=None, categorical=False, labels=None, ratio_note="ratio <1 favors C8",
          prefix="M4 lookup with known arrival angle · "):
    hybrid = path.name.startswith("hybrid_")
    n = data.shape[0]
    layout = (n, 2) if hybrid else (1, n)
    fig, axes = plt.subplots(*layout, squeeze=False,
                             figsize=(11.4, 3.2*n) if hybrid else (14, 4.3),
                             layout="constrained")
    if ratio:
        note += f" · {ratio_note}"
    fig.suptitle(f"{prefix}{title}\n{note}", fontsize=12)
    labels = labels or ["C8", "M4", "C8 / M4" if ratio else "Both"]
    finite = data[:2][np.isfinite(data[:2]) & (data[:2]>0)]
    lo = max(1e-14, float(np.min(finite, initial=1)), float(np.max(finite, initial=0))*1e-9)
    hi = max(lo*10, float(np.max(finite, initial=0)))
    base = LogNorm(lo, hi)
    colors = ["#777777", "#008baa", "#b35c16", "#d6bc4f", "#09712c", "#6d3a81"]
    classes = ["Neither clears cell", "Only C8 clears cell", "Only M4 clears cell",
               "Both clear · timing incomplete", "Both clear · C8 faster", "Both clear · M4 no slower"]
    for i, values in enumerate(data):
        axs = list(axes[i]) if hybrid else [axes[0, i]]
        is_ratio = ratio and i == 2
        if categorical:
            cmap, norm = ListedColormap(colors), BoundaryNorm(np.arange(-.5,6),6)
        elif fraction:
            cmap, norm = "viridis", plt.Normalize(0,1)
        elif is_ratio:
            cmap, norm = "RdBu_r", LogNorm(.01,100)
        else:
            cmap, norm = "turbo", base
        mesh_data = np.maximum(values, norm.vmin) if isinstance(norm, LogNorm) else values
        for j, ax in enumerate(axs):
            ax.set_facecolor("#e1e1e1")
            mesh = ax.pcolormesh(xe, ye, mesh_data, shading="flat", cmap=cmap, norm=norm)
            panel = "" if categorical else labels[i]
            decorate(ax, panel, bool(j))
            if not np.isfinite(values).any():
                ax.text(.5,.5,"No comparable data",transform=ax.transAxes,ha="center")
        if not categorical:
            bar = fig.colorbar(mesh, ax=axs, pad=.02)
            marker = 1 if is_ratio else gate
            if marker is not None and norm.vmin <= marker <= norm.vmax:
                bar.ax.axhline(marker, color="black", lw=1)
    if categorical:
        fig.legend(handles=[Patch(facecolor=c,label=t) for c,t in zip(colors,classes)],
                   loc="outside lower center", ncol=3, fontsize=8)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--canonical", required=True, type=Path)
    p.add_argument("--hybrid", required=True, type=Path)
    p.add_argument("--historical", required=True, type=Path)
    p.add_argument("--plots", default=ROOT/"plot"/"m7_c8_m4", type=Path)
    p.add_argument("--results", default=ROOT/"results", type=Path)
    a = p.parse_args()
    a.plots.mkdir(parents=True, exist_ok=True)
    a.results.mkdir(parents=True, exist_ok=True)
    ns = _namespace()
    rec = read(ROOT/"random_photons_numba_with_returns.npz")
    d = read(a.canonical)
    ids = d["idx"]
    center = 1000*np.column_stack([rec[f"start_{axis}_km"][ids] for axis in "xyz"])
    normal = -np.column_stack([rec[f"start_dir_{axis}"][ids] for axis in "xyz"])
    out = d["values"]
    direction = 1e6*np.arctan2(np.linalg.norm(np.cross(out[:,:,3:6], normal[:,None]),axis=2),
                                     np.sum(out[:,:,3:6]*normal[:,None],axis=2))
    impact = np.linalg.norm(out[:,:,:3]-center[:,None],axis=2)
    path = np.abs(out[:,:,6]-1000*rec["path_length_km"][ids,None])
    optical = np.abs(out[:,:,7]-1000*rec["path_length_optical_km"][ids,None])
    error = np.stack((impact,direction,path,optical/0.299792458,optical),axis=2)
    x = rec["end_x_meridian_km"][ids]
    north = (rec["R_E_km"]+rec["end_h_km"][ids])*np.cos(np.deg2rad(rec["end_phi_deg"][ids]))-rec["R_E_km"]
    xe, ye = ns["PLOT_XEDGES"], ns["PLOT_ZEDGES"]
    ns["LINE_OBS_H_KM"] = float(np.median(rec["obs_h_km"][ids]))
    def decorate_canonical(ax, title, _):
        ns["decorate_axes"](ax, title, ns["ZENITH_LINES_DEG"], ns["LINE_OBS_H_KM"])
        ax.get_legend().remove()
        if title == "C8":
            handles, labels = ax.get_legend_handles_labels()
            ax.legend([*handles, Patch(facecolor="#e1e1e1")], [*labels, "No data"],
                      loc="upper right", framealpha=.85, fontsize=7)
    cells = cell_index(x,north,xe,ye)
    quantities = ("impact_m","direction_urad","path_m","time_ns","optical_m")
    summary = []
    status_rows = []
    regions = []
    def summarize(dataset, errs, statuses, times, rows, valid, timed, metrics, plotted, aperture=None):
        opt = errs[:,:,metrics.index("optical_m")]
        full = valid.all(axis=1)
        route_ok = valid & (opt<=.03) & (aperture if aperture is not None else True)
        for m, name in enumerate(("C8", "M4")):
            ok = valid[:,m]
            pair = timed
            values, counts = np.unique(statuses[:,m], return_counts=True)
            status_rows.extend(dict(dataset=dataset,method=name,status=int(code),
                                    reason=STATUS_NAMES.get(int(code), "unknown"),count=int(count))
                               for code,count in zip(values,counts))
            summary.append(dict(dataset=dataset,method=name,tested=len(ok),answered=int(ok.sum()),
                                paired_answers=int(full.sum()),over_3cm=int((ok & (opt[:,m]>.03)).sum()),
                                worst_optical_m=float(np.max(opt[ok,m],initial=0)),
                                paired_optical_wins=int(np.sum(full & (opt[:,m]<opt[:,1-m]))),
                                matched_timed=int(pair.sum()),median_cpp_us=float(np.median(times[pair,m])/1000) if pair.any() else "",
                                median_c8_over_m4_cpp_time=float(np.median(times[pair,0]/times[pair,1])) if pair.any() else "",
                                c8_only_clears_cells=sum(r["c8_clears_cell"] and not r["m4_clears_cell"] for r in rows),
                                m4_only_clears_cells=sum(r["m4_clears_cell"] and not r["c8_clears_cell"] for r in rows),
                                both_clear_cells=sum(r["m4_clears_cell"] and r["c8_clears_cell"] for r in rows),
                                plotted_photons=int(plotted.sum()),answered_and_qualified=int(route_ok[:,m].sum())))

    cr, cv, ct = compare("canonical",error,d["status"],d["runtime_ns"],cells,xe,ye,quantities,np.mean,
                         a.plots,a.results,decorate_canonical)
    summarize("canonical",error,d["status"],d["runtime_ns"],cr,cv,ct,quantities,cells>=0)
    zen = rec["zenith_deg"][ids]
    above = rec["end_h_km"][ids] >= rec["obs_h_km"][ids]
    ray_classes = {
        "source above, sight <85°": above & (zen < 85),
        "source above, sight 85–89°": above & (zen >= 85) & (zen < 89),
        "source above, sight 89–90°": above & (zen >= 89) & (zen <= 90),
        "source above, sight >90°": above & (zen > 90),
        "source below": ~above,
    }
    for label, mask in ray_classes.items():
        paired = mask & cv.all(axis=1)
        for method, mi in (("C8",0),("M4",1)):
            valid = mask & cv[:,mi]
            regions.append(dict(region=label,method=method,photons=int(mask.sum()),
                                answers=int(valid.sum()),over_3cm=int(np.sum(valid & (optical[:,mi]>.03))),
                                paired=int(paired.sum()),paired_wins=int(np.sum(paired & (optical[:,mi]<optical[:,1-mi]))),
                                median_optical_m=float(np.median(optical[valid,mi])) if valid.any() else "",
                                worst_optical_m=float(np.max(optical[valid,mi])) if valid.any() else "",
                                negative_extension=int(np.sum(valid & (out[:,mi,9]<0)))))
    write(a.results/"M7_C8_M4_canonical_regions.csv", regions)

    h = read(a.historical)
    v = read(a.hybrid)
    idx = v["idx"]
    if len(idx) != len(set(idx)) or not np.array_equal(np.sort(idx), np.arange(len(h["theta_index"]))):
        raise RuntimeError("hybrid coverage differs from original archive")
    he = np.stack((v["c8_error"],h["m4_error"][idx]),axis=1)
    he = np.concatenate((he, he[:,:,3:4]*0.299792458),axis=2)
    quantities = (*h["metrics"], "optical_m")
    native = np.where(v["c8_status"]!=0,v["c8_status"],v["plane_status"])
    status = np.column_stack((native,np.where(h["m4_status"][idx]=="ok",0,23)))
    angles,heights = h["theta_deg"],h["height_m"]/1000
    xe,ye = _edges(angles),_edges(heights,True)
    cell = h["height_index"][idx]*len(angles)+h["theta_index"][idx]
    def decorate_hybrid(ax,title,zoom):
        ax.set(yscale="log", xlim=(85,96) if zoom else (0,100),
               xlabel="Sight zenith (degrees)", ylabel="Emission altitude (km)",
               title=f"{title} · {85 if zoom else 0}°–{96 if zoom else 100}°")
        ax.axhline(2.944,color="#474747",ls=":",lw=.7)
        ax.axvline(90,color="#474747",ls="--",lw=.7)
    ap = np.column_stack((v["c8_hit"],h["m4_hit"][idx])) == h["reference_hit"][idx,None]
    hr,hv,ht = compare("hybrid",he,status,v["runtime_ns"],cell,xe,ye,quantities,np.max,
                       a.plots,a.results,decorate_hybrid,ap)
    summarize("hybrid",he,status,v["runtime_ns"],hr,hv,ht,quantities,cell>=0,ap)
    hybrid_regions = []
    for low, high in zip((0,10,30,45,85,90), (10,30,45,85,90,101)):
        region = [r for r in hr if low <= (r["x_lo"]+r["x_hi"])/2 < high]
        paired_optical = [r["c8_over_m4_optical_m"] for r in region if np.isfinite(r["c8_over_m4_optical_m"])]
        timed = [r["c8_over_m4_time"] for r in region if np.isfinite(r["c8_over_m4_time"])]
        hybrid_regions.append(dict(zenith_lo=low,zenith_hi=high,cells=len(region),
                                   paired_optical_cells=len(paired_optical),
                                   c8_lower_optical_cells=sum(v<1 for v in paired_optical),
                                   paired_runtime_cells=len(timed),
                                   c8_faster_cells=sum(v<1 for v in timed),
                                   only_c8_clears=sum(r["c8_clears_cell"] and not r["m4_clears_cell"] for r in region),
                                   only_m4_clears=sum(r["m4_clears_cell"] and not r["c8_clears_cell"] for r in region)))
    write(a.results/"M7_C8_M4_hybrid_regions.csv",hybrid_regions)
    write(a.results/"M7_C8_M4_map_summary.csv",summary)
    write(a.results/"M7_C8_M4_map_status.csv",status_rows)
    for row in summary:
        print(row)


if __name__ == "__main__":
    main()
