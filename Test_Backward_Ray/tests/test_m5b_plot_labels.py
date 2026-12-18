"""M5b map figure: the panel wording patches, pinned.

`scripts/m5b_plot_map.py` relabels the notebook's panel titles by string replacement, and a
replacement that silently fails to match is invisible in the figure (the run still succeeds and
prints the win fractions).  That already happened once with `extra_left`, so the behaviour is
pinned here: the inversion panel gets the leg/node note, the table panel gets its own note, and
neither note leaks into the ratio panel.
"""
from scripts import m5b_plot_map as pm


class _Recorder:
    """Stands in for the notebook's decorate_axes: records the title, draws nothing."""

    def __init__(self):
        self.titles = []

    def __call__(self, ax, title, *args, **kwargs):
        self.titles.append(title)


def _titles(inv_label, extra_left="", table_note="", strip_error=False):
    rec = _Recorder()
    ns = {"decorate_axes": rec}
    pm._patch_decorate(ns, inv_label, extra_left, strip_error=strip_error, table_note=table_note)
    ns["decorate_axes"](None, "Forward lookup: Mean position-equivalent error, smoothed σ=0.9")
    ns["decorate_axes"](None, "Straight chord: Mean position-equivalent error, smoothed σ=0.9")
    ns["decorate_axes"](None, "Which is better? (position-equivalent), smoothed σ=0.9")
    return rec.titles


def test_inversion_and_table_panels_get_their_notes():
    inv = "Forward inversion (leg 128 nodes):"
    left = " [s*dtheta_emit: a direction diagnostic, NOT a reconstruction]"
    right = " [reconstruction; gate dropped (Q2) - 1 cm is a reference, not a gate: 10 708 fails]"
    inv_t, tab_t, ratio_t = _titles(inv, left, right)

    assert inv_t.startswith(inv)
    assert inv_t.endswith(left)
    assert tab_t.startswith("Curved-ray table:")
    assert tab_t.endswith(right)
    # the ratio panel belongs to neither row side and must stay clean
    assert ratio_t == "Which is faster? (position-equivalent), smoothed σ=0.9"
    assert left not in ratio_t and right not in ratio_t


def test_notes_do_not_leak_between_panels():
    inv = "Forward inversion (leg 256 nodes):"
    inv_t, tab_t, _ = _titles(inv, " [passes the gate: 0 fails]", " [gate: 495 fails]")
    assert inv_t.endswith(" [passes the gate: 0 fails]")
    assert "495" not in inv_t
    assert tab_t.endswith(" [gate: 495 fails]")
    assert "0 fails" not in tab_t


def test_time_mode_drops_the_word_error():
    inv = "Forward inversion (leg 24 nodes, 19 us each):"
    inv_t, tab_t, _ = _titles(inv, " (flat; parity)", " (PYTHON warm lookup)", strip_error=True)
    assert "error" not in inv_t and "error" not in tab_t
    assert inv_t.endswith(" (flat; parity)")
    assert tab_t.endswith(" (PYTHON warm lookup)")


class _FakeAx:
    """Just enough axes for the in-panel note: only `ax.text(...)` is used."""

    transAxes = "axes-transform"        # the real call passes transform=ax.transAxes

    def __init__(self):
        self.texts = []

    def text(self, x, y, s, **kwargs):
        self.texts.append(s)


def test_flat_rows_explain_themselves_inside_the_panel():
    """Direction and position are flat at the floor by construction; the panel must say why.

    `theta_emit` comes from the conserved invariant (`u sin theta = p`), so it is identical at 24,
    128 and 256 nodes while `s` moves by metres - a panel that is uniformly at the bottom of a
    shared 5-decade scale therefore has to carry its own explanation.
    """
    rec = _Recorder()
    ns = {"decorate_axes": rec}
    inv = "Forward inversion (leg 128 nodes):"
    pm._patch_decorate(ns, inv,
                       inv_text="theta_emit = atan2(p, sqrt(du (2p+du))) - algebraic",
                       tab_text="exactly 0 on 79 981 photons, up to 43.3 urad")

    ax_inv, ax_tab, ax_ratio = _FakeAx(), _FakeAx(), _FakeAx()
    ns["decorate_axes"](ax_inv, "Forward lookup: Mean direction error, smoothed sigma=0.9")
    ns["decorate_axes"](ax_tab, "Straight chord: Mean direction error, smoothed sigma=0.9")
    ns["decorate_axes"](ax_ratio, "Which is better? (direction), smoothed sigma=0.9")

    assert len(ax_inv.texts) == 1 and "algebraic" in ax_inv.texts[0]
    assert len(ax_tab.texts) == 1 and "43.3 urad" in ax_tab.texts[0]
    assert ax_ratio.texts == []              # the ratio panel owns neither side


def test_no_note_means_no_text():
    rec = _Recorder()
    ns = {"decorate_axes": rec}
    pm._patch_decorate(ns, "Forward inversion (leg 128 nodes):")
    ax = _FakeAx()
    ns["decorate_axes"](ax, "Forward lookup: Mean path length error")
    assert ax.texts == []

