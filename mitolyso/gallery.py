"""Object gallery: small crops of individual objects for visual QC.

Looking at a ratio histogram tells you *that* two populations exist; it
does not tell you that the objects in the left-hand peak are the ones you
would have called mitolysosomes by eye.  This module makes the montage
that answers that question — one column per object, showing EGFP, mScarlet3
and the merge — so a cutoff can be checked rather than assumed.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd


def _stretch(a: np.ndarray, hi: float) -> np.ndarray:
    return np.clip(a / max(hi, 1e-9), 0, 1)


def object_gallery(
    green: np.ndarray,
    red: np.ndarray,
    objects: pd.DataFrame,
    half_size_px: int = 28,
    zoom: int = 3,
    max_objects: int = 15,
    sort_by: Optional[str] = "area_um2",
) -> np.ndarray:
    """Return an RGB montage: rows = EGFP / mScarlet3 / merge.

    Both channels are stretched with a *shared* scale, so the relative
    brightness of green and red in the merge is meaningful.  Scaling each
    channel to its own percentile — the usual default — makes a dim object
    with equal green and red look convincingly magenta, which is exactly
    the mistake this figure exists to catch.
    """
    if not len(objects):
        return np.zeros((10, 10, 3), dtype=np.uint8)

    sub = objects
    if sort_by and sort_by in sub.columns:
        sub = sub.sort_values(sort_by, ascending=False)
    sub = sub.head(max_objects)

    pos_g = green[green > 0]
    pos_r = red[red > 0]
    hi = max(
        np.percentile(pos_g, 99.5) if pos_g.size else 1.0,
        np.percentile(pos_r, 99.5) if pos_r.size else 1.0,
    )

    S = int(half_size_px)
    tile = 2 * S * zoom
    gap = 4
    n = len(sub)
    header = 16
    sheet = np.zeros((tile * 3 + gap * 2 + header, n * (tile + gap), 3), dtype=np.float32)

    labels = []
    ny, nx = green.shape
    for k, (_, row) in enumerate(sub.iterrows()):
        y, x = int(row["y"]), int(row["x"])
        y0, x0 = np.clip(y - S, 0, max(ny - 2 * S, 0)), np.clip(x - S, 0, max(nx - 2 * S, 0))
        g = _stretch(green[y0:y0 + 2 * S, x0:x0 + 2 * S], hi)
        r = _stretch(red[y0:y0 + 2 * S, x0:x0 + 2 * S], hi)
        if g.shape != (2 * S, 2 * S):
            continue
        z = np.zeros_like(g)
        panels = [
            np.stack([z, g, z], -1),                 # EGFP
            np.stack([r, z, r * 0.55], -1),          # mScarlet3
            np.stack([r, g, r * 0.55], -1),          # merge
        ]
        for j, pan in enumerate(panels):
            big = np.repeat(np.repeat(pan, zoom, 0), zoom, 1)
            ty, tx = header + j * (tile + gap), k * (tile + gap)
            sheet[ty:ty + tile, tx:tx + tile] = big
        labels.append((k * (tile + gap) + 2, row))

    out = (sheet * 255).astype(np.uint8)

    # Tag each column with the object id and its score, so a suspicious
    # column in the montage can be found in the objects CSV and on the
    # overlay image without counting positions.
    try:
        from PIL import Image, ImageDraw

        im = Image.fromarray(out)
        draw = ImageDraw.Draw(im)
        font = _font(11)
        for x, row in labels:
            oid = int(row["object_id"]) if "object_id" in row else -1
            sc = row.get("score", np.nan)
            txt = f"#{oid}" + (f"  {sc:.2f}" if np.isfinite(sc) else "")
            _text(draw, (x, 2), txt, (230, 192, 0), font)
        out = np.asarray(im)
    except Exception:
        pass
    return out


def _font(size: int):
    """A scalable font on Linux, macOS or Windows, with a safe fallback."""
    from PIL import ImageFont

    for name in (
        "DejaVuSans.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "C:/Windows/Fonts/segoeui.ttf",
        "C:/Windows/Fonts/arial.ttf",
        "C:/Windows/Fonts/calibri.ttf",
    ):
        try:
            return ImageFont.truetype(name, size)
        except Exception:
            continue
    for attempt in (lambda: ImageFont.load_default(size),
                    ImageFont.load_default):
        try:
            return attempt()
        except Exception:
            continue
    return None  # _text() falls back to Pillow's own default


def _text(draw, xy, s, fill, font, anchor=None) -> None:
    """draw.text that tolerates a bitmap fallback font.

    Pillow raises if an anchor is given for a non-scalable font, which is
    what turns up when none of the font files above exist. Falling back to
    an unanchored draw keeps the label slightly misplaced rather than
    aborting the whole overlay.
    """
    try:
        draw.text(xy, s, fill=fill, font=font, anchor=anchor)
    except Exception:
        try:
            draw.text(xy, s, fill=fill, font=font)
        except Exception:
            pass


def overlay_image(
    green: np.ndarray,
    red: np.ndarray,
    objects: Optional[pd.DataFrame] = None,
    cell_labels: Optional[np.ndarray] = None,
    object_labels: Optional[np.ndarray] = None,
    pixel_size_um: Optional[float] = None,
    label_objects: bool = True,
    font_size: int = 13,
) -> np.ndarray:
    """Full-field RGB overlay: outlined, numbered objects on the merge.

    Every called object is traced and tagged with its ``object_id``, which
    is the same id as in the objects CSV — so any number on the picture can
    be looked up to see its area, both channel intensities and score, and
    conversely any surprising row in the table can be found on the image.
    Verification is the whole point of this figure, so the object outline
    is the true segmented boundary rather than a fixed-radius circle: the
    boundary is what the area measurement was made from, and a circle
    would hide a bad one.
    """
    from PIL import Image, ImageDraw
    from skimage.segmentation import find_boundaries

    pos_g, pos_r = green[green > 0], red[red > 0]
    hi_g = np.percentile(pos_g, 99.5) if pos_g.size else 1.0
    hi_r = np.percentile(pos_r, 99.5) if pos_r.size else 1.0
    g, r = _stretch(green, hi_g), _stretch(red, hi_r)
    rgb = np.stack([r, g, r * 0.55], -1)

    if cell_labels is not None:
        rgb[find_boundaries(cell_labels, mode="outer")] = (0.1, 0.45, 1.0)
    if object_labels is not None and np.any(object_labels):
        rgb[find_boundaries(object_labels, mode="outer")] = (1.0, 1.0, 0.0)

    im = Image.fromarray((rgb * 255).astype(np.uint8))
    draw = ImageDraw.Draw(im)
    ny, nx = green.shape

    if cell_labels is not None:
        from scipy import ndimage as ndi

        ids = [int(c) for c in np.unique(cell_labels) if c]
        if ids:
            for cid, (cy, cx) in zip(
                ids, ndi.center_of_mass(cell_labels > 0, cell_labels, ids)
            ):
                _text(draw, (cx, cy), f"cell {cid}", (120, 190, 255),
                      _font(font_size + 2), "mm")

    if label_objects and objects is not None and len(objects):
        hits = objects[objects.get("is_mitolysosome", False) == True]  # noqa: E712
        font = _font(font_size)
        for _, row in hits.iterrows():
            cy, cx = float(row["y"]), float(row["x"])
            tx = min(cx + 10, nx - 4)
            ty = max(cy - 11, 4)
            # a dark halo keeps the number legible over bright network
            for dx, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                _text(draw, (tx + dx, ty + dy), str(int(row["object_id"])),
                      (0, 0, 0), font, "lm")
            _text(draw, (tx, ty), str(int(row["object_id"])),
                  (255, 255, 0), font, "lm")

    if pixel_size_um:
        bar_um = 10.0
        bar_px = int(round(bar_um / pixel_size_um))
        if 20 < bar_px < nx * 0.6:
            x1, y1 = nx - 30, ny - 30
            draw.rectangle([x1 - bar_px, y1 - 5, x1, y1], fill=(255, 255, 255))
            _text(draw, (x1 - bar_px / 2, y1 - 12), f"{bar_um:g} um",
                  (255, 255, 255), _font(font_size), "mb")

    return np.asarray(im)
