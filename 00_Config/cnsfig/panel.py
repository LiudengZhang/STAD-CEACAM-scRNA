"""The frame every panel script draws inside: slot, canvas, guards, save."""


import sys
from pathlib import Path

_CONFIG = Path(__file__).resolve().parent.parent
if str(_CONFIG) not in sys.path:
    sys.path.insert(0, str(_CONFIG))

import panel_style_cns as style  # noqa: E402
import slots  # noqa: E402

__all__ = ["Panel"]

SCALE = 4

TYPE_KW = dict(title_fontsize=7, fontsize_legend=6, legend_fontsize=6)


class Panel:
    """One printed panel's slot, canvas, guards and output path."""

    SCALE = SCALE

    def __init__(self, figure, letter, script, *, small_pt,
                 letter_gutter_mm=0.0):
        self.figure = figure
        self.letter = str(letter)
        self.dir = Path(script).resolve().parent
        self.small_pt = float(small_pt)
        self.letter_gutter_mm = float(letter_gutter_mm)

        self.w_mm, self.h_mm = slots.size_mm(figure, self.letter)
        self.letter_cell = slots.letter_cell_mm(figure, self.letter)
        self.letter_fit = (self.letter_cell[0] + self.letter_gutter_mm,
                           self.letter_cell[1])

        self.tick_pt_at_build = style.tick_pt()
        self.mark = self.tick_pt_at_build / (self.small_pt * SCALE)
        self.area = self.mark ** 2

        self._applied = False

    def apply(self, **overrides) -> str:
        """Apply the cnsplots style at TYPE_KW sizes. Idempotent."""
        family = style.apply(**{**TYPE_KW, **overrides})
        if not self._applied:
            print(f"  type set in {family}; body {style.body_pt():g} pt, "
                  f"ticks/legend {style.tick_pt():g} pt; MARK {self.mark:.3f}")
            self._applied = True
        return family

    def subplots(self, *args, **kwargs):
        """`style.subplots_mm` at this panel's slot, with the style applied."""
        self.apply()
        return style.subplots_mm(self.w_mm, self.h_mm, *args, **kwargs)

    def canvas(self, **kwargs):
        """`style.figure_mm` at this panel's slot, for a figure whose axes are"""
        self.apply()
        return style.figure_mm(self.w_mm, self.h_mm, **kwargs)

    def fit(self, fig, pad_mm=0.6, *, reserve_letter=True):
        """`style.fit_margins` with this panel's letter cell and gutter."""
        return style.fit_margins(fig, pad_mm=pad_mm, cell_mm=self.letter_fit,
                                 reserve_letter=reserve_letter)

    def check(self, fig):
        """Raise if any ink left the canvas or entered the letter cell."""
        over = style.overflow_mm(fig)
        if max(over) > 0:
            raise RuntimeError(
                f"ink outside the {self.w_mm} x {self.h_mm} mm canvas "
                f"(l,r,b,t mm): {over}")
        intruders = style.letter_clear(fig, self.letter_cell)
        if intruders:
            raise RuntimeError(f"ink under the panel letter cell: {intruders}")

    def finish(self, fig, stem, **save_kw):
        """Check the two guards, then write `<panel dir>/<stem>` 1:1."""
        if "bbox_inches" in save_kw:
            raise TypeError(
                "bbox_inches would crop the canvas to the ink, and a panel is "
                "drawn at the millimetre size it prints at. Refused here so "
                "that it cannot be passed panel by panel.")
        self.check(fig)
        out = self.dir / str(stem)
        written = style.save_panel(fig, out, **save_kw)
        print(f"  Saved: {out}.[svg|pdf|png] at {self.w_mm:g} x "
              f"{self.h_mm:g} mm")
        return written

    def __repr__(self):
        return (f"Panel(figure={self.figure}, letter={self.letter!r}, "
                f"{self.w_mm:g} x {self.h_mm:g} mm, mark={self.mark:.4f})")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        from panel_selftest import self_test
        sys.exit(self_test())
    print(__doc__)
    sys.exit(0)
