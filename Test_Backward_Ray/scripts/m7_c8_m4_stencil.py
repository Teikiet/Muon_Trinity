"""Build only the stored M4 nodes used by a known scalar query."""

import math
import numpy as np

from scripts.m5b_headtohead import extinction, primary_model
from tbr.backward_table import BackwardTable, DownwardTable
from tbr.backward_table_numba import build_values_numba, build_values_numba_downward


def stencil(nodes, x):
    if x == nodes[0]:
        return np.array([0])
    if x == nodes[-1]:
        return np.array([len(nodes)-1])
    start = np.clip(np.searchsorted(nodes, x)-1, 0, len(nodes)-4)
    return np.arange(start, start+4)


def build_stencil(observer, height, theta, n=500):
    """Return full node coordinates and the four actual production stencil values.

    The unused values stay NaN so an accidentally different stencil produces a
    visible refusal. The warm C++ lookup still searches the full grid.
    """
    model, ext = primary_model(), extinction()
    opts = dict(n_p=n, heights=[height], observer_asl_m=observer, build_values=False)
    cosine = math.cos(math.radians(theta))
    if height < observer:
        m4 = DownwardTable(model, ext, theta_max_deg=150., quadrature_mode="legacy", **opts)
        grid = m4.xi_nodes[0]
        delta = m4.cos_critical[0]-cosine
        x = math.sqrt(max(0.,delta))
        indices = np.unique(np.r_[0,stencil(grid,x)])
        m4.values.fill(np.nan)
        if delta >= 0 and x<=grid[-1]:
            m4.xi_nodes = np.ascontiguousarray(grid[indices][None])
            m4.n_p = len(indices)
            m4.values[:, indices] = build_values_numba_downward(m4)
        m4.xi_nodes = grid[None]
        m4.n_p = n
        return m4,"down"

    m4 = BackwardTable(model, ext, **opts)
    m4.direct.fill(np.nan)
    m4.grazing.fill(np.nan)
    u, w = m4.u_nodes, m4.w_nodes
    if theta <= 90:
        u_wanted = stencil(u, 0. if theta == 90 else cosine)
        w_wanted = np.array([n-1])
    else:
        delta = cosine-m4.cos_limit
        if delta<0:
            return m4,"up"
        u_wanted = np.array([0])
        w_wanted = stencil(w, math.sqrt(delta))
    # The Numba builder gives the first grazing node the exact ground invariant
    # and copies the first direct row into the final grazing row. Preserve those
    # endpoints, even when they lie outside the requested stencil.
    u_wanted = np.unique(np.r_[0,u_wanted])
    w_wanted = np.unique(np.r_[0,w_wanted,n-1])
    size = max(len(u_wanted),len(w_wanted))
    def pad(ids):
        missing = size-len(ids)
        return np.sort(np.r_[ids,np.setdiff1d(np.arange(n),ids)[:missing]])
    ui, wi = pad(u_wanted), pad(w_wanted)
    m4.u_nodes, m4.w_nodes, m4.n_p = u[ui],w[wi],size
    direct,grazing = build_values_numba(m4)
    m4.direct[ui],m4.grazing[wi] = direct,grazing
    m4.u_nodes,m4.w_nodes,m4.n_p = u,w,n
    return m4,"up"
