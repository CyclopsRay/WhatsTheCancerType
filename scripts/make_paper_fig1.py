#!/usr/bin/env python3
"""Final paper Fig. 1: the talk_recap schematic with "inferred direction" in panel b.

Draws make_talk_figures.recap() (schematic only, no data needed) and relabels the matched-direction
arrow, then writes FIGDIR/talk_recap_v5.png.

Usage: python scripts/make_paper_fig1.py figures
"""
import shutil
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_talk_figures as mt  # noqa: E402

_draw = mt.direction_small


def relabelled(ax, *a, **k):
    _draw(ax, *a, **k)
    for t in ax.texts:
        if t.get_text() == "real direction":
            t.set_text("inferred direction")
            x, y = t.get_position()
            lo, hi = ax.get_xlim()
            t.set_position((x - 0.05 * (hi - lo), y))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    mt.direction_small = relabelled
    with tempfile.TemporaryDirectory() as tmp:  # recap() writes talk_recap.png; keep the original
        mt.recap(None, Path(tmp))
        shutil.move(str(Path(tmp) / "talk_recap.png"), str(out / "talk_recap_v5.png"))
    print("wrote", out / "talk_recap_v5.png")
