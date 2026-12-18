"""Copy the notebook figures into draft/figs/ without their own 'Fig N.' title line.

The notebooks number their figures independently of the thesis (Fig 1, 2, 2b, 3, 4), so the title line
baked into each PNG disagrees with the figure number LaTeX assigns. The cropped copies in draft/figs/
take precedence over ../figs through \\graphicspath; the originals in figs/ are not changed.
Usage (repo root):  python draft/scripts/crop_figure_titles.py
"""
import pathlib

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "figs"
DST = ROOT / "draft" / "figs"
NAMES = ["fig1_calendar_s1.png", "fig2_cycle_by_arm.png", "fig2b_pi_by_crate.png",
         "fig3_replicate_noise.png", "fig4_calendar_fit.png"]


def crop_title(src, dst, pad=0.012):
    """Cut the first block of inked rows (the title) and keep a small margin above what follows."""
    im = Image.open(src).convert("RGB")
    ink = (np.asarray(im.convert("L")) < 200).any(axis=1)
    end = int(np.argmax(ink))
    while end < len(ink) and ink[end]:
        end += 1
    nxt = end
    while nxt < len(ink) and not ink[nxt]:
        nxt += 1
    cut = max(end, nxt - int(pad * im.height))
    im.crop((0, cut, im.width, im.height)).save(dst)
    return cut


if __name__ == "__main__":
    DST.mkdir(parents=True, exist_ok=True)
    for name in NAMES:
        print(name, "rows removed:", crop_title(SRC / name, DST / name))
