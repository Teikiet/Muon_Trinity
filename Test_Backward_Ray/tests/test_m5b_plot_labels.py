"""M5b map figure: the panel wording patches, pinned.

`scripts/m5b_plot_map.py` relabels the notebook's panel titles by string replacement, wraps them (the
notebook sets one long line at fontsize 11, and our titles carry gate verdicts and protocol notes on
top of that, so adjacent panels ran into each other) and can add an in-panel note.  A replacement
that silently fails to match is invisible in the figure - the run still succeeds - so the behaviour
is pinned here.
"""
from scripts import m5b_plot_map as pm


def _flat(text):
    """Whitespace-normalised, so wrapping does not affect the assertions."""
    return " ".join(str(text).split())


class _Recorder:
    """Stands in for the notebook's decorate_axes: the patch calls it, then writes to the axes."""

    def __call__(self, ax, title, *args, **kwargs):
        return None


class _FakeAx:
    """Records what the patched decorator writes: the wrapped title and any in-panel note."""

    transAxes = "axes-transform"        # the real call passes transform=ax.transAxes

    def __init__(self):
        self.titles = []
        self.texts = []

    def set_title(self, text, **kwargs):
        self.titles.append(text)

    def text(self, x, y, s, **kwargs):
        self.texts.append(s)


def _axes(inv_label, extra_left="", table_note="", strip_error=False, inv_text="", tab_text=""):
    """Three panels (inversion / table / ratio) as the notebook's make_comparison_row would draw."""
    ns = {"decorate_axes": _Recorder()}
    pm._patch_decorate(ns, inv_label, extra_left, strip_error=strip_error, table_note=table_note,
                       inv_text=inv_text, tab_text=tab_text)
    axes = [_FakeAx() for _ in range(3)]
    ns["decorate_axes"](axes[0], "Forward lookup: Mean position-equivalent error, smoothed sigma=0.9")
    ns["decorate_axes"](axes[1], "Straight chord: Mean position-equivalent error, smoothed sigma=0.9")
    ns["decorate_axes"](axes[2], "Which is better? (position-equivalent), smoothed sigma=0.9")
    return axes


def test_inversion_and_table_panels_get_their_notes():
    inv = "Forward inversion (leg 128 nodes):"
    left = " [s*dtheta_emit: a direction diagnostic, NOT a reconstruction]"
    right = " [reconstruction; gate dropped (Q2) - 1 cm is a reference, not a gate: 10 708 fails]"
    ax_inv, ax_tab, ax_ratio = _axes(inv, left, right)

    assert _flat(ax_inv.titles[0]).startswith(inv)
    assert _flat(ax_inv.titles[0]).endswith(_flat(left))
    assert _flat(ax_tab.titles[0]).startswith("Curved-ray table:")
    assert _flat(ax_tab.titles[0]).endswith(_flat(right))
    # the ratio panel belongs to neither row side and must stay clean
    assert _flat(ax_ratio.titles[0]) == "Which is faster? (position-equivalent), smoothed sigma=0.9"
    assert "NOT a reconstruction" not in _flat(ax_ratio.titles[0])


def test_notes_do_not_leak_between_panels():
    inv = "Forward inversion (leg 256 nodes):"
    ax_inv, ax_tab, _ = _axes(inv, " [passes the gate: 0 fails]", " [gate: 495 fails]")
    assert _flat(ax_inv.titles[0]).endswith("[passes the gate: 0 fails]")
    assert "495" not in _flat(ax_inv.titles[0])
    assert _flat(ax_tab.titles[0]).endswith("[gate: 495 fails]")
    assert "0 fails" not in _flat(ax_tab.titles[0])


def test_time_mode_drops_the_word_error():
    inv = "Forward inversion (leg 24 nodes, 19 us each):"
    ax_inv, ax_tab, _ = _axes(inv, " (flat; parity)", " (PYTHON warm lookup)", strip_error=True)
    assert "error" not in _flat(ax_inv.titles[0])
    assert "error" not in _flat(ax_tab.titles[0])
    assert _flat(ax_inv.titles[0]).endswith("(flat; parity)")


def test_long_titles_are_wrapped_so_panels_do_not_collide():
    """The notebook writes one long line at fontsize 11; ours carry verdicts and protocol notes."""
    inv = "Forward inversion (leg 256 nodes, 204.9 us = 456x C++):"
    note = (" (flat; 1.06x - PARITY with the PYTHON table, and 256 nodes is the only setting that "
            "passes the accuracy gate)")
    ax_inv, _, _ = _axes(inv, note)
    title = ax_inv.titles[0]
    assert "\n" in title, "a 150-character title must be wrapped"
    assert max(len(line) for line in title.split("\n")) <= 72
    assert _flat(title).endswith(_flat(note))


def test_flat_rows_explain_themselves_inside_the_panel():
    """Direction and position are flat at the floor by construction; the panel must say why."""
    inv = "Forward inversion (leg 128 nodes):"
    ax_inv, ax_tab, ax_ratio = _axes(
        inv, inv_text="theta_emit = atan2(p, sqrt(du (2p+du))) - algebraic",
        tab_text="exactly 0 on 79 981 photons, up to 43.3 urad")

    assert len(ax_inv.texts) == 1 and "algebraic" in ax_inv.texts[0]
    assert len(ax_tab.texts) == 1 and "43.3 urad" in ax_tab.texts[0]
    assert ax_ratio.texts == []              # the ratio panel owns neither side


def test_no_note_means_no_text():
    ax_inv, _, _ = _axes("Forward inversion (leg 128 nodes):")
    assert ax_inv.texts == []
