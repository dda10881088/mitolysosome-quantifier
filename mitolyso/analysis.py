"""Mitolysosome detection and quantification.

Assay
-----
Cells express a tandem matrix-targeted reporter (COX8 MTS-EGFP-mScarlet3).
On delivery of mitochondria to the lysosome the acidic lumen quenches EGFP
while mScarlet3 persists, so a *mitolysosome* is a region that is
mScarlet3-positive and EGFP-negative.

Approach
--------
1.  Cells are segmented (Cellpose, an imported mask, the reporter signal
    itself, or the whole field as one "cell").
2.  Inside every cell, thresholds for the mitochondrial (red) and EGFP
    (green) channels are computed *per cell*, so that differences in
    transfection level between cells do not shift the classification.
3.  A per-pixel EGFP/mScarlet3 ratio image is built and divided by that
    same cell's EGFP-positive network ratio.  After this normalisation an
    intact mitochondrion reads ~1 and a fully quenched mitolysosome reads
    ~0, in every cell, whatever its expression level.
4.  Mitolysosomes are the connected regions of the mitochondrial mask
    whose normalised ratio falls below the cutoff.  **No shape criterion
    is applied**: a mitolysosome is defined by its colour, not its form,
    and engulfed material is often not punctate.
5.  The cutoff is chosen from the pixel-level ratio histogram, which is
    bimodal — a network mode near 1 and a quenched mode near 0 — and the
    cutoff belongs in the trough between them.

The most defensible way to place the cutoff is a bafilomycin A1 (or
chloroquine) control: run it through and set the cutoff where the control
count falls to its floor.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, asdict, field
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, segmentation

from .imageio import LoadedImage

# --------------------------------------------------------------------------
# parameters
# --------------------------------------------------------------------------

THRESHOLD_METHODS = [
    "otsu", "li", "triangle", "yen", "mean", "manual", "background+k*sd",
]

CELL_SOURCES = ["whole image", "cellpose", "mask file", "reporter signal"]

RATIO_MODES = ["normalized (per-cell)", "raw"]

# The statistic thresholded to call a region "EGFP-negative".
#
# After per-cell normalisation these are not independent choices: with
# g' = G/G_network and r' = R/R_network, the ratio is g'/r' and the
# difference index is (r'-g')/(r'+g'), which are strictly monotonic
# functions of one another -- index > c is exactly ratio < (1-c)/(1+c).
# Choosing between them is therefore a numerical decision, not a
# biological one. The index is the better-behaved of the two because it is
# bounded in [-1, 1] and cannot blow up where the red signal is small,
# which is why it is the default. The plain difference is genuinely
# different: it is intensity-weighted, so a bright mitolysosome scores
# higher than a dim one of the same colour.
STATISTICS = [
    "difference index (R-G)/(R+G)",
    "ratio EGFP/mScarlet3",
    "difference R-G",
]

# For the ratio, a mitolysosome scores LOW; for the two difference
# statistics it scores HIGH.
def statistic_is_above(stat: str) -> bool:
    return not stat.startswith("ratio")


def default_cutoff(stat: str) -> float:
    return 0.35 if stat.startswith("ratio") else 0.50

DETECTION_METHODS = [
    "colour statistic (recommended)",
    "blob / punctate only",
]


@dataclass
class Params:
    """Everything the pipeline needs. Saved next to the results as JSON."""

    # --- channels -------------------------------------------------------
    green_channel: int = 0
    red_channel: int = 1
    pixel_size_um: float = 0.0  # 0 = take it from the file metadata

    # --- preprocessing --------------------------------------------------
    median_filter_px: int = 0
    seg_blur_sigma: float = 0.8
    subtract_background: bool = True
    bleed_green_into_red: float = 0.0
    bleed_red_into_green: float = 0.0

    # --- cells ----------------------------------------------------------
    cell_source: str = "reporter signal"
    cellpose_model: str = "cyto3"
    cellpose_channel: int = -1  # -1 = use the red channel
    cellpose_diameter: float = 0.0  # 0 = auto
    min_cell_area_um2: float = 100.0
    require_object_in_cell: bool = True

    # --- mitochondrial (red) mask --------------------------------------
    mito_threshold_method: str = "otsu"
    mito_threshold_value: float = 0.0
    mito_threshold_k: float = 3.0

    # --- EGFP mask (used only for the per-cell network reference) -------
    gfp_threshold_method: str = "otsu"
    gfp_threshold_value: float = 0.0
    gfp_threshold_k: float = 3.0
    gfp_dilate_px: int = 1

    # --- detection ------------------------------------------------------
    detection_method: str = "colour statistic (recommended)"
    ratio_smooth_um: float = 0.12
    open_radius_px: int = 0      # 0 = no morphological filtering at all
    min_peak_score: float = 0.60  # object must contain a strongly quenched core
    min_area_um2: float = 0.05
    max_area_um2: float = 0.0     # 0 = no upper limit
    min_circularity: float = 0.0  # 0 = no shape criterion
    watershed_split: bool = False
    exclude_image_border: bool = True
    min_red_snr: float = 2.0

    # --- classification -------------------------------------------------
    statistic: str = "difference index (R-G)/(R+G)"
    ratio_mode: str = "normalized (per-cell)"
    ratio_cutoff: float = 0.50

    # --- bookkeeping ----------------------------------------------------
    condition: str = ""
    experiment: str = ""

    def to_json(self, path: str) -> None:
        with open(path, "w") as fh:
            json.dump(asdict(self), fh, indent=2)

    @classmethod
    def from_json(cls, path: str) -> "Params":
        with open(path) as fh:
            data = json.load(fh)
        known = {f for f in cls.__dataclass_fields__}
        return cls(**{k: v for k, v in data.items() if k in known})


# --------------------------------------------------------------------------
# result container
# --------------------------------------------------------------------------

@dataclass
class Result:
    """Everything produced for one image.

    The expensive work — cell segmentation, per-cell thresholds, the
    normalised ratio image — is done once and kept here.  Changing the
    cutoff only re-runs the cheap part (threshold, label, measure), so
    :meth:`reclassify` returns in well under a second and the object
    outlines always match the cutoff actually in force.
    """

    image_name: str
    params: Params
    pixel_size_um: float
    objects: pd.DataFrame
    cells: pd.DataFrame
    cell_labels: np.ndarray
    object_labels: np.ndarray
    mito_mask: np.ndarray
    gfp_mask: np.ndarray
    score_img: np.ndarray
    green: np.ndarray  # background-subtracted
    red: np.ndarray
    warnings: List[str] = field(default_factory=list)
    _cell_meta: List[dict] = field(default_factory=list)

    @property
    def px_area(self) -> float:
        return self.pixel_size_um ** 2

    def reclassify(self, cutoff: float, mode: Optional[str] = None) -> "Result":
        """Re-segment and re-measure at a new cutoff."""
        p = self.params
        p.ratio_cutoff = float(cutoff)
        if mode:
            p.ratio_mode = mode

        if p.detection_method.startswith("colour"):
            lbl = _segment_by_score(
                self.mito_mask, self.score_img, self.cell_labels,
                cutoff, p, self.px_area,
            )
            self.object_labels = lbl
            self.objects = _measure_objects(
                lbl, self.green, self.red, self.cell_labels,
                self._cell_meta, self.px_area, p,
            )
            _tag_columns(self.objects, self.image_name, p)
            self.objects["is_mitolysosome"] = self.objects["passes_filters"]
        else:
            above = statistic_is_above(p.statistic)
            obj = self.objects
            if len(obj):
                hit = obj["score"] > cutoff if above else obj["score"] < cutoff
                obj["is_mitolysosome"] = obj["passes_filters"] & hit
            else:
                obj["is_mitolysosome"] = pd.Series(dtype=bool)

        self.cells = _summarise_cells(self.objects, self.cells)
        return self

    @property
    def mitolysosomes(self) -> pd.DataFrame:
        if not len(self.objects):
            return self.objects
        return self.objects[self.objects["is_mitolysosome"]]

    def score_pixels(self, max_n: int = 200_000) -> np.ndarray:
        """The colour statistic at every mitochondrial pixel.

        This is the distribution to read the cutoff off. It is bimodal by
        construction -- an intact-network mode and a quenched mode -- and,
        unlike an object-level histogram, it does not presuppose that the
        cutoff is already roughly right.
        """
        vals = self.score_img[self.mito_mask]
        vals = vals[np.isfinite(vals)]
        if vals.size > max_n:
            idx = np.random.default_rng(0).choice(vals.size, max_n, replace=False)
            vals = vals[idx]
        return vals


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------

_THRESHOLD_FUNCS = {
    "otsu": filters.threshold_otsu,
    "li": filters.threshold_li,
    "triangle": filters.threshold_triangle,
    "yen": filters.threshold_yen,
    "mean": filters.threshold_mean,
}


def _threshold_value(pixels, method, manual, k, bg_mu, bg_sd) -> float:
    """Threshold for one channel inside one cell."""
    if method == "manual":
        return float(manual)
    if method == "background+k*sd":
        return float(bg_mu + k * bg_sd)
    fn = _THRESHOLD_FUNCS.get(method, filters.threshold_otsu)
    pixels = pixels[np.isfinite(pixels)]
    if pixels.size < 32 or np.allclose(pixels.max(), pixels.min()):
        return float(pixels.max() if pixels.size else 0.0) + 1.0
    try:
        return float(fn(pixels))
    except Exception:
        return float(np.percentile(pixels, 99))


def _robust_background(channel: np.ndarray, region: np.ndarray) -> Tuple[float, float]:
    """Median / MAD background level of one channel inside a region.

    The median rather than the mean, because the "background" region
    inevitably clips a few dim mitochondria and out-of-focus haze, and a
    mean would be pulled upwards by them.  This matters on detectors whose
    offset is set so that true background reads as a hard zero (common on
    older PMT systems): there the correct background *is* zero, and only a
    robust estimator will say so.

    Noise is the median absolute deviation scaled to a Gaussian sigma; on
    zero-clipped data the MAD can legitimately be 0, so a floor of one
    count keeps SNR finite.
    """
    if not region.any():
        return 0.0, 1.0
    vals = channel[region]
    med = float(np.median(vals))
    mad = float(np.median(np.abs(vals - med)))
    return med, max(1.4826 * mad, 1.0)


def _remove_small(mask: np.ndarray, min_px: int) -> np.ndarray:
    """Drop connected components smaller than ``min_px`` pixels.

    Hand-rolled rather than ``skimage.morphology.remove_small_objects``
    because that function's signature changed across recent skimage
    releases and this tool has to run against whatever version is
    installed.
    """
    if min_px <= 1:
        return mask
    lbl, n = ndi.label(mask)
    if n == 0:
        return mask
    sizes = np.bincount(lbl.ravel())
    keep = sizes >= min_px
    keep[0] = False
    return keep[lbl]


def suggest_cutoff(values: np.ndarray, statistic: str) -> Optional[float]:
    """Propose a cutoff at the valley between the two modes, or None.

    Deliberately *not* Otsu.  Otsu always returns a split, so on an image
    with few or no mitolysosomes it obediently carves the intact-network
    mode in half and reports a cutoff near zero — which would then count a
    large part of the healthy network as mitolysosome.  That failure is
    worst exactly in the low-mitophagy conditions, i.e. usually the
    controls, so it would inflate the baseline and shrink the effect being
    measured.

    So: find the dominant (network) mode, look for a genuinely separate
    second mode beyond it, and return the trough between them.  If there
    is no second mode, return None rather than a number — "this image
    contains no detectable mitolysosome population" is the correct answer,
    and the cutoff should then come from a positive control or from the
    pooled distribution of the whole experiment.
    """
    vals = np.asarray(values, dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size < 2000:
        return None

    above = statistic_is_above(statistic)
    # Trim only the tail *away* from the quenched mode. Clipping the other
    # side would cut off the very population being looked for: fully
    # quenched pixels pile up against the limit of the statistic.
    if above:
        lo, hi = np.percentile(vals, 0.2), vals.max()
    else:
        lo, hi = vals.min(), np.percentile(vals, 99.8)
    vals = vals[(vals >= lo) & (vals <= hi)]
    if vals.size < 2000 or np.allclose(hi, lo):
        return None

    counts, edges = np.histogram(vals, bins=120)
    centres = 0.5 * (edges[:-1] + edges[1:])
    smooth = ndi.gaussian_filter1d(counts.astype(float), 2.0)
    if not above:  # ratio: the quenched mode sits below the network mode
        smooth = smooth[::-1]
        centres = centres[::-1]

    i1 = int(np.argmax(smooth))
    if smooth.size - i1 < 12:
        return None

    # A sentinel lets the final bin qualify as a maximum: when quenching is
    # complete the second mode piles up against the end of the range and
    # would otherwise never be recognised as a peak at all.
    ext = np.concatenate([smooth, [-np.inf]])

    best = None
    for k in range(i1 + 5, smooth.size):
        if not (ext[k] >= ext[k - 1] and ext[k] >= ext[k + 1]):
            continue
        peak2 = smooth[k]
        if peak2 < 0.004 * smooth[i1]:
            continue
        trough = smooth[i1 + 1:k].min()
        if trough > 0.6 * peak2:      # not actually separated
            continue
        if best is None or peak2 > best[1]:
            best = (k, peak2)
    if best is None:
        return None

    seg = smooth[i1 + 1:best[0]]
    if not seg.size:
        return None
    valley = i1 + 1 + int(np.argmin(seg))
    return float(centres[valley])


def suggest_cutoff_pooled(value_arrays: List[np.ndarray], statistic: str):
    """Cutoff from every image at once — the way it should be chosen.

    A cutoff picked on one image is a property of that image.  Pooling the
    pixel statistic over the whole experiment gives the second mode enough
    weight to be visible even though most images contribute few
    mitolysosome pixels, and yields one number to apply to every
    condition.
    """
    arrays = [np.asarray(v, float) for v in value_arrays if v is not None and len(v)]
    if not arrays:
        return None
    pooled = np.concatenate(arrays)
    if pooled.size > 2_000_000:
        pooled = np.random.default_rng(0).choice(pooled, 2_000_000, replace=False)
    return suggest_cutoff(pooled, statistic)


def _combine(g, r, statistic: str, red_thr=None, red_scale: float = 1.0):
    """Combine the two (already per-cell normalised) channels into one score.

    ``red_thr`` is the local mitochondrial threshold, used only to floor
    the denominator of the ratio: without it, pixels where the red signal
    is near zero produce huge or negative ratios that are pure noise. The
    difference statistics need no such guard, which is one of the reasons
    the index is the default.
    """
    if statistic.startswith("ratio"):
        floor = 1e-3
        if red_thr is not None:
            floor = np.maximum(0.2 * np.asarray(red_thr) / max(red_scale, 1e-9), 1e-3)
        return g / np.maximum(r, floor)
    if statistic.startswith("difference index"):
        denom = g + r
        return np.where(denom > 1e-9, (r - g) / np.maximum(denom, 1e-9), np.nan)
    return r - g


def _disk(radius: int) -> np.ndarray:
    return morphology.disk(max(int(radius), 1))


def _circularity(area_px: float, perimeter: float) -> float:
    if perimeter <= 0:
        return 0.0
    return float(min(4.0 * np.pi * area_px / (perimeter ** 2), 1.0))


# --------------------------------------------------------------------------
# cell segmentation
# --------------------------------------------------------------------------

def segment_cells(img, p, pixel_size_um, mask_path=None):
    """Return a label image of cells (0 = outside any cell)."""
    warnings: List[str] = []
    ny, nx = img.shape_yx
    src = p.cell_source

    if src == "whole image":
        return np.ones((ny, nx), dtype=np.int32), warnings

    if src == "mask file":
        if not mask_path:
            warnings.append("No mask file found; using the whole image.")
            return np.ones((ny, nx), dtype=np.int32), warnings
        from .imageio import load_image

        lbl = load_image(mask_path).data[0].astype(np.int32)
        if lbl.shape != (ny, nx):
            warnings.append("Mask shape does not match image; using whole image.")
            return np.ones((ny, nx), dtype=np.int32), warnings
        if set(np.unique(lbl)) <= {0, 1, 255}:
            lbl = measure.label(lbl > 0).astype(np.int32)
        return lbl, warnings

    if src == "cellpose":
        try:
            from cellpose import models

            ch_idx = p.cellpose_channel if p.cellpose_channel >= 0 else p.red_channel
            plane = img.channel(ch_idx)
            try:  # cellpose >= 4
                model = models.CellposeModel(gpu=False)
                out = model.eval(plane, diameter=(p.cellpose_diameter or None))
            except TypeError:  # cellpose 2/3 signature
                model = models.Cellpose(gpu=False, model_type=p.cellpose_model)
                out = model.eval(
                    plane, diameter=(p.cellpose_diameter or None), channels=[0, 0]
                )
            lbl = np.asarray(out[0]).astype(np.int32)
        except ImportError:
            warnings.append(
                "Cellpose is not installed (pip install cellpose); "
                "using the reporter signal instead."
            )
            return _cells_from_signal(img, p, pixel_size_um), warnings
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"Cellpose failed ({exc}); using the reporter signal.")
            return _cells_from_signal(img, p, pixel_size_um), warnings
    else:
        lbl = _cells_from_signal(img, p, pixel_size_um)

    return _drop_small_cells(lbl, p.min_cell_area_um2, pixel_size_um), warnings


def _cells_from_signal(img, p, pixel_size_um: float) -> np.ndarray:
    """Cell footprints from the reporter signal itself.

    Needed when only the two reporter channels are imaged, so there is no
    bright-field or whole-cell marker to segment on.

    The important subtlety: the cell footprint is *not* the mitochondrial
    footprint.  Mitochondria occupy only a few percent of the frame, and
    mitolysosomes in particular sit away from the tubular network, often in
    mitochondria-poor perinuclear regions.  A mask drawn tightly around the
    network therefore discards exactly the objects being counted.  So the
    signal is blurred on a cell-sized (not organelle-sized) scale,
    thresholded loosely, closed, hole-filled to recover the nucleus, and
    dilated out to the cell margin.
    """
    def um(x: float) -> int:
        return max(int(round(x / max(pixel_size_um, 1e-6))), 1)

    signal = img.channel(p.red_channel) + img.channel(p.green_channel)
    sm = filters.gaussian(signal, sigma=um(1.0), preserve_range=True)

    nz = sm[sm > 0]
    if nz.size < 100:
        return np.zeros(sm.shape, dtype=np.int32)
    try:
        thr = min(filters.threshold_otsu(sm), filters.threshold_triangle(sm))
    except Exception:
        thr = float(np.percentile(nz, 50))
    mask = sm > max(thr * 0.5, np.percentile(nz, 20))

    mask = ndi.binary_closing(mask, structure=_disk(um(1.5)))
    mask = ndi.binary_fill_holes(mask)
    mask = ndi.binary_dilation(mask, structure=_disk(um(0.8)))
    mask = ndi.binary_fill_holes(mask)

    min_px = int(p.min_cell_area_um2 / max(pixel_size_um ** 2, 1e-9))
    mask = _remove_small(mask, max(min_px, 16))
    if not mask.any():
        return np.zeros(sm.shape, dtype=np.int32)

    dist = ndi.distance_transform_edt(mask)
    from skimage.feature import peak_local_max

    coords = peak_local_max(
        dist, labels=mask, min_distance=um(8.0), exclude_border=False
    )
    markers = np.zeros(mask.shape, dtype=np.int32)
    for i, (yy, xx) in enumerate(coords, start=1):
        markers[yy, xx] = i
    if markers.max() > 1:
        lbl = segmentation.watershed(-dist, markers, mask=mask)
    else:
        lbl = measure.label(mask)
    return lbl.astype(np.int32)


def _drop_small_cells(lbl, min_area_um2, pixel_size_um):
    min_px = int(min_area_um2 / max(pixel_size_um ** 2, 1e-9))
    if min_px <= 1:
        return lbl
    keep = _remove_small(lbl > 0, min_px)
    out = np.where(keep, lbl, 0)
    return measure.label(out > 0).astype(np.int32) if out.max() else out.astype(np.int32)


# --------------------------------------------------------------------------
# detection
# --------------------------------------------------------------------------

def _segment_by_score(
    mito_mask: np.ndarray,
    score: np.ndarray,
    cell_labels: np.ndarray,
    cutoff: float,
    p: Params,
    px_area: float,
) -> np.ndarray:
    """Mitolysosomes = mitochondrial regions whose colour statistic passes.

    This is a direct transcription of the biological definition --
    mScarlet3-positive, EGFP-negative -- and it deliberately imposes no
    shape criterion, because material delivered to a lysosome is not
    reliably punctate: it can be an elongated fragment, a cluster, or an
    irregular blob, and a circularity filter would silently drop those.

    Two cleanups are applied, and neither is a shape prior on the object
    itself.  A morphological opening removes structures thinner than its
    radius: the red PSF is slightly wider than the green one, so the very
    edge of every tubule is genuinely EGFP-poor and would otherwise
    produce a lattice of one-pixel-thick false shells tracing the whole
    network.  A minimum area then removes single-pixel noise.  Both act on
    thickness and size, not on roundness, so a long thin mitolysosome
    survives as long as it is more than a couple of pixels across.
    """
    above = statistic_is_above(p.statistic)
    ok = np.isfinite(score)
    passing = (score > cutoff) if above else (score < cutoff)
    mask = mito_mask & ok & passing
    if p.require_object_in_cell:
        mask &= cell_labels > 0
    if p.open_radius_px > 0:
        mask = ndi.binary_opening(mask, structure=_disk(p.open_radius_px))
    min_px = max(int(round(p.min_area_um2 / max(px_area, 1e-12))), 1)
    mask = _remove_small(mask, min_px)
    if not mask.any():
        return np.zeros(mask.shape, dtype=np.int32)

    lbl = _watershed(mask) if p.watershed_split else measure.label(mask)

    # Require a strongly quenched core.
    #
    # This replaces morphological opening as the defence against false
    # positives at the network's edge. The red PSF is slightly wider than
    # the green one, so the outer rim of every tubule is genuinely
    # EGFP-poor and creeps just past the cutoff -- but only just, whereas a
    # real mitolysosome contains pixels that are almost completely
    # quenched. Judging an object by how extreme its core gets is a
    # criterion on colour, which is what defines the structure; opening
    # would instead have judged it on thickness, and thin real objects
    # exist.
    if p.min_peak_score > 0 and lbl.max():
        ids = np.arange(1, lbl.max() + 1)
        q = 90 if above else 10
        peak = ndi.labeled_comprehension(
            score, lbl, ids, lambda v: np.percentile(v, q), float, np.nan
        )
        keep = (peak >= p.min_peak_score) if above else (peak <= p.min_peak_score)
        lut = np.zeros(lbl.max() + 1, dtype=bool)
        lut[1:] = keep
        lbl = measure.label(lut[lbl])

    if p.exclude_image_border and lbl.max():
        lbl = measure.label(segmentation.clear_border(lbl) > 0)
    return lbl.astype(np.int32)


def _find_candidates_blob(
    red, cell, mito_thr, p, min_px, max_px,
) -> np.ndarray:
    """Punctate-only detector, kept as an alternative to the ratio method.

    Finds round, locally-bright objects in the red channel by a
    difference-of-Gaussians and grows each seed to its own half-maximum
    contour.  Useful when you specifically want punctate objects (for
    example to compare against a published punctum-counting protocol), but
    it will miss non-punctate mitolysosomes by construction.
    """
    from skimage.feature import peak_local_max

    out = np.zeros(red.shape, dtype=bool)
    if not cell.any():
        return out

    r_min = max(np.sqrt(min_px / np.pi), 1.0)
    # Cap the detection scale. max_area is a filter on the grown object,
    # not the size of blob to hunt for: letting sigma run up to the
    # max-area radius makes the whole network outrank a 0.5 µm punctum.
    r_max = max(min(np.sqrt(max_px / np.pi), r_min * 4.0), r_min + 1.0)

    # Deliberately not scale-normalised (no factor of sigma): that
    # normalisation exists to compare blobs across scales and would
    # re-introduce the large-scale bias described above.
    sigmas = np.geomspace(max(r_min / 1.6, 0.7), max(r_max / 1.6, 1.0), 4)
    response = None
    for s in sigmas:
        dog = filters.gaussian(red, s, preserve_range=True) - filters.gaussian(
            red, s * 1.6, preserve_range=True
        )
        response = dog if response is None else np.maximum(response, dog)

    search = cell & (red > mito_thr)
    if not search.any():
        return out
    seed_level = max(float(np.percentile(response[search], 25)), 1e-9)

    coords = peak_local_max(
        response, labels=search, min_distance=max(int(round(r_min)), 2),
        threshold_abs=seed_level, exclude_border=False,
    )
    if not len(coords):
        return out

    smooth = filters.gaussian(red, max(r_min / 2.0, 0.6), preserve_range=True)
    order = np.argsort(-smooth[coords[:, 0], coords[:, 1]])
    win = int(np.ceil(r_max)) + 3
    ny, nx = red.shape
    claimed = np.zeros(red.shape, dtype=bool)

    for idx in order:
        y, x = int(coords[idx, 0]), int(coords[idx, 1])
        if claimed[y, x]:
            continue
        y0, y1 = max(y - win, 0), min(y + win + 1, ny)
        x0, x1 = max(x - win, 0), min(x + win + 1, nx)
        sub = red[y0:y1, x0:x1]
        level = max(0.5 * float(smooth[y, x]), mito_thr)
        m = (sub >= level) & cell[y0:y1, x0:x1] & ~claimed[y0:y1, x0:x1]
        if not m[y - y0, x - x0]:
            continue
        lbl_sub, _ = ndi.label(m)
        comp = lbl_sub == lbl_sub[y - y0, x - x0]
        area = int(comp.sum())
        if area < min_px or area > max_px:
            continue
        pr = measure.regionprops(comp.astype(np.uint8))[0]
        if _circularity(pr.area, pr.perimeter_crofton) < p.min_circularity:
            continue
        out[y0:y1, x0:x1] |= comp
        claimed[y0:y1, x0:x1] |= comp
    return out


def _watershed(mask: np.ndarray) -> np.ndarray:
    from skimage.feature import peak_local_max

    dist = ndi.distance_transform_edt(mask)
    coords = peak_local_max(dist, labels=mask, min_distance=2, exclude_border=False)
    markers = np.zeros(mask.shape, dtype=np.int32)
    for i, (r, c) in enumerate(coords, start=1):
        markers[r, c] = i
    if markers.max() == 0:
        return measure.label(mask)
    return segmentation.watershed(-dist, markers, mask=mask)


# --------------------------------------------------------------------------
# main pipeline
# --------------------------------------------------------------------------

def analyze(img: LoadedImage, p: Params, cell_labels=None, mask_path=None) -> Result:
    """Run the full pipeline on one image."""
    warnings: List[str] = []

    px = p.pixel_size_um or img.pixel_size_um or 0.0
    if not px:
        px = 1.0
        warnings.append(
            "No pixel size in the file metadata and none given — areas are in "
            "pixels, not µm². Set the pixel size before trusting any area."
        )
    px_area = px * px

    green_raw = img.channel(p.green_channel).astype(np.float32)
    red_raw = img.channel(p.red_channel).astype(np.float32)

    sat_level = float(max(green_raw.max(), red_raw.max()))
    green_sat = float(np.mean(green_raw >= sat_level * 0.999)) if sat_level else 0.0

    green = green_raw.copy()
    red = red_raw.copy()
    if p.bleed_green_into_red:
        red = red - p.bleed_green_into_red * green_raw
    if p.bleed_red_into_green:
        green = green - p.bleed_red_into_green * red_raw

    if p.median_filter_px > 0:
        green = ndi.median_filter(green, size=int(p.median_filter_px))
        red = ndi.median_filter(red, size=int(p.median_filter_px))

    if p.seg_blur_sigma > 0:
        green_seg = filters.gaussian(green, p.seg_blur_sigma, preserve_range=True)
        red_seg = filters.gaussian(red, p.seg_blur_sigma, preserve_range=True)
    else:
        green_seg, red_seg = green, red

    # --- cells ----------------------------------------------------------
    if cell_labels is None:
        cell_labels, w = segment_cells(img, p, px, mask_path)
        warnings += w
    cell_ids = [int(c) for c in np.unique(cell_labels) if c != 0]
    if not cell_ids:
        warnings.append("No cells were segmented in this image.")

    shape = cell_labels.shape
    mito_mask = np.zeros(shape, dtype=bool)
    gfp_mask = np.zeros(shape, dtype=bool)
    bg_green = np.zeros(shape, dtype=np.float32)
    bg_red = np.zeros(shape, dtype=np.float32)
    thr_red_img = np.zeros(shape, dtype=np.float32)

    cell_rows: List[dict] = []

    for cid in cell_ids:
        cell = cell_labels == cid
        n_cell_px = int(cell.sum())
        if n_cell_px < 4:
            continue

        thr_r0 = _threshold_value(red_seg[cell], "otsu", 0, 0, 0, 0)
        rough = cell & (red_seg > thr_r0)
        bg_region = cell & ~ndi.binary_dilation(rough, structure=_disk(5))
        if bg_region.sum() < 50:
            bg_region = cell & ~rough
        if bg_region.sum() < 50:
            bg_region = cell

        g_bg_mu, g_bg_sd = _robust_background(green, bg_region)
        r_bg_mu, r_bg_sd = _robust_background(red, bg_region)
        if not p.subtract_background:
            g_bg_mu = r_bg_mu = 0.0
        bg_green[cell] = g_bg_mu
        bg_red[cell] = r_bg_mu

        seg_bg_g = _robust_background(green_seg, bg_region)
        seg_bg_r = _robust_background(red_seg, bg_region)
        thr_r = _threshold_value(
            red_seg[cell], p.mito_threshold_method, p.mito_threshold_value,
            p.mito_threshold_k, seg_bg_r[0], seg_bg_r[1],
        )
        thr_g = _threshold_value(
            green_seg[cell], p.gfp_threshold_method, p.gfp_threshold_value,
            p.gfp_threshold_k, seg_bg_g[0], seg_bg_g[1],
        )

        cell_mito = cell & (red_seg > thr_r)
        cell_gfp = cell & (green_seg > thr_g)
        mito_mask |= cell_mito
        gfp_mask |= cell_gfp
        thr_red_img[cell] = thr_r

        cell_rows.append({
            "cell_id": cid,
            "cell_area_um2": n_cell_px * px_area,
            "mito_threshold": thr_r,
            "gfp_threshold": thr_g,
            "bg_green": g_bg_mu,
            "bg_red": r_bg_mu,
            "bg_green_sd": g_bg_sd,
            "bg_red_sd": r_bg_sd,
            "mito_area_um2": float(cell_mito.sum()) * px_area,
            "gfp_pos_area_um2": float(cell_gfp.sum()) * px_area,
        })

    green_m = green - bg_green
    red_m = red - bg_red

    # --- per-cell network reference ratio -------------------------------
    # The EGFP-positive part of the mitochondrial mask is, by definition,
    # the un-quenched network. Its intensity-weighted G/R ratio is what
    # "an intact mitochondrion in this cell" looks like, and dividing by
    # it is what makes one cutoff valid across cells of different
    # expression level.
    for row in cell_rows:
        cell = cell_labels == row["cell_id"]
        net = cell & mito_mask & gfp_mask
        if net.sum() < 20:
            net = cell & mito_mask
        g_sum = float(green_m[net].sum()) if net.any() else 0.0
        r_sum = float(red_m[net].sum()) if net.any() else 0.0
        row["network_area_um2"] = float(net.sum()) * px_area
        row["network_green_mean"] = g_sum / max(net.sum(), 1)
        row["network_red_mean"] = r_sum / max(net.sum(), 1)
        row["network_ratio"] = (g_sum / r_sum) if r_sum > 0 else np.nan

    # --- the colour statistic, per pixel --------------------------------
    # Both channels are smoothed with the SAME kernel before combining.
    # Photon noise on a per-pixel ratio or difference of two 12-bit PMT
    # channels is severe, and smoothing each channel identically averages
    # it down without shifting the boundary between them.
    sig = max(p.ratio_smooth_um / max(px, 1e-9), 0.5)
    gs = filters.gaussian(green_m, sig, preserve_range=True)
    rs = filters.gaussian(red_m, sig, preserve_range=True)

    score = np.full(shape, np.nan, dtype=np.float32)
    normalise = p.ratio_mode.startswith("normalized")
    for row in cell_rows:
        cell = cell_labels == row["cell_id"]
        gn = row["network_green_mean"]
        rn = row["network_red_mean"]
        if normalise and gn > 0 and rn > 0:
            # per-cell normalisation: an intact mitochondrion reads 1 in
            # both channels whatever the cell's expression level
            g = gs[cell] / gn
            r = rs[cell] / rn
        else:
            g, r = gs[cell], rs[cell]
            if normalise:
                warnings.append(
                    f"Cell {row['cell_id']}: no usable EGFP-positive network, "
                    "so its statistic could not be normalised."
                )
        score[cell] = _combine(g, r, p.statistic, thr_red_img[cell], rn if normalise else 1.0)

    # --- detect ---------------------------------------------------------
    min_px = max(int(round(p.min_area_um2 / px_area)), 1)
    max_px = (
        max(int(round(p.max_area_um2 / px_area)), min_px + 1)
        if p.max_area_um2 > 0 else int(1e9)
    )

    if p.detection_method.startswith("colour"):
        obj_lbl = _segment_by_score(
            mito_mask, score, cell_labels, p.ratio_cutoff, p, px_area
        )
    else:
        cand = np.zeros(shape, dtype=bool)
        for row in cell_rows:
            cell = cell_labels == row["cell_id"]
            cand |= _find_candidates_blob(
                red_seg, cell, row["mito_threshold"], p, min_px, max_px
            )
        obj_lbl = _watershed(cand) if p.watershed_split else measure.label(cand)
        if p.exclude_image_border and obj_lbl.max():
            obj_lbl = measure.label(segmentation.clear_border(obj_lbl) > 0)

    objects = _measure_objects(
        obj_lbl, green_m, red_m, cell_labels, cell_rows, px_area, p, min_px, max_px,
    )
    _tag_columns(objects, img.name, p)

    if p.detection_method.startswith("colour"):
        # already thresholded during segmentation
        objects["is_mitolysosome"] = objects["passes_filters"]
    elif len(objects):
        hit = (
            objects["score"] > p.ratio_cutoff
            if statistic_is_above(p.statistic)
            else objects["score"] < p.ratio_cutoff
        )
        objects["is_mitolysosome"] = objects["passes_filters"] & hit
    else:
        objects["is_mitolysosome"] = pd.Series(dtype=bool)

    cells = pd.DataFrame(cell_rows)
    if len(cells):
        cells.insert(0, "image", img.name)
        if p.condition:
            cells.insert(0, "condition", p.condition)
        if p.experiment:
            cells.insert(0, "experiment", p.experiment)
        cells["green_saturated_fraction"] = green_sat
    cells = _summarise_cells(objects, cells)

    if green_sat > 0.001:
        warnings.append(
            f"{green_sat * 100:.1f}% of EGFP pixels are at the top of the range. "
            "Saturation compresses the ratio and causes undercounting."
        )

    return Result(
        image_name=img.name, params=p, pixel_size_um=px,
        objects=objects, cells=cells,
        cell_labels=cell_labels, object_labels=obj_lbl,
        mito_mask=mito_mask, gfp_mask=gfp_mask, score_img=score,
        green=green_m, red=red_m, warnings=warnings, _cell_meta=cell_rows,
    )


# --------------------------------------------------------------------------
# measurement / summary
# --------------------------------------------------------------------------

_OBJ_COLS = [
    "object_id", "cell_id", "y", "x", "area_um2", "area_px",
    "circularity", "solidity", "eccentricity", "major_axis_um", "minor_axis_um",
    "green_mean", "red_mean", "green_max", "red_max",
    "green_norm", "red_norm", "score", "ratio", "norm_ratio", "diff_index",
    "red_snr", "network_ratio", "passes_filters", "reject_reason",
]


def _measure_objects(
    lbl, green, red, cell_labels, cell_rows, px_area, p,
    min_px: Optional[int] = None, max_px: Optional[int] = None,
) -> pd.DataFrame:
    """One row per detected object, with every statistic side by side.

    All three colour statistics are reported for every object regardless
    of which one drove the segmentation, so a result can be re-examined
    (or a reviewer's preferred metric supplied) without re-running.
    """
    if min_px is None:
        min_px = max(int(round(p.min_area_um2 / max(px_area, 1e-12))), 1)
    if max_px is None:
        max_px = (
            max(int(round(p.max_area_um2 / max(px_area, 1e-12))), min_px + 1)
            if p.max_area_um2 > 0 else int(1e9)
        )
    if lbl.max() == 0:
        return pd.DataFrame(columns=_OBJ_COLS)

    by_cell = {r["cell_id"]: r for r in cell_rows}
    props = measure.regionprops(lbl)
    ids = np.array([pr.label for pr in props])
    g_mean = np.asarray(ndi.mean(green, labels=lbl, index=ids), dtype=float)
    r_mean = np.asarray(ndi.mean(red, labels=lbl, index=ids), dtype=float)
    g_max = np.asarray(ndi.maximum(green, labels=lbl, index=ids), dtype=float)
    r_max = np.asarray(ndi.maximum(red, labels=lbl, index=ids), dtype=float)
    px = np.sqrt(max(px_area, 1e-12))
    normalise = p.ratio_mode.startswith("normalized")

    rows = []
    for i, pr in enumerate(props):
        yy, xx = pr.centroid
        cid = int(cell_labels[int(round(yy)), int(round(xx))])
        meta = by_cell.get(cid, {})
        gn_ref = float(meta.get("network_green_mean", 0.0) or 0.0)
        rn_ref = float(meta.get("network_red_mean", 0.0) or 0.0)
        net_ratio = float(meta.get("network_ratio", np.nan) or np.nan)

        gm, rm = float(g_mean[i]), float(r_mean[i])
        if normalise and gn_ref > 0 and rn_ref > 0:
            gnorm, rnorm = gm / gn_ref, rm / rn_ref
        else:
            gnorm, rnorm = gm, rm

        ratio = gm / rm if rm > 0 else np.inf
        norm_ratio = gnorm / rnorm if rnorm > 0 else np.inf
        denom = gnorm + rnorm
        ndi_val = (rnorm - gnorm) / denom if denom > 1e-9 else np.nan
        if p.statistic.startswith("ratio"):
            score = norm_ratio
        elif p.statistic.startswith("difference index"):
            score = ndi_val
        else:
            score = rnorm - gnorm

        circ = _circularity(pr.area, pr.perimeter_crofton)
        sd = float(meta.get("bg_red_sd", 0.0) or 0.0)
        snr = rm / sd if sd > 0 else np.inf

        reasons = []
        if not (min_px <= pr.area <= max_px):
            reasons.append("area")
        if p.min_circularity > 0 and circ < p.min_circularity:
            reasons.append("circularity")
        if p.require_object_in_cell and cid == 0:
            reasons.append("outside cell")
        if snr < p.min_red_snr:
            reasons.append("low red SNR")

        rows.append({
            "object_id": int(pr.label), "cell_id": cid,
            "y": float(yy), "x": float(xx),
            "area_um2": pr.area * px_area, "area_px": int(pr.area),
            "circularity": circ, "solidity": float(pr.solidity),
            "eccentricity": float(pr.eccentricity),
            "major_axis_um": float(pr.axis_major_length) * px,
            "minor_axis_um": float(pr.axis_minor_length) * px,
            "green_mean": gm, "red_mean": rm,
            "green_max": float(g_max[i]), "red_max": float(r_max[i]),
            "green_norm": gnorm, "red_norm": rnorm,
            "score": float(score) if np.isfinite(score) else np.nan,
            "ratio": float(ratio) if np.isfinite(ratio) else np.nan,
            "norm_ratio": float(norm_ratio) if np.isfinite(norm_ratio) else np.nan,
            "diff_index": float(ndi_val) if np.isfinite(ndi_val) else np.nan,
            "red_snr": float(snr) if np.isfinite(snr) else np.nan,
            "network_ratio": net_ratio if np.isfinite(net_ratio) else np.nan,
            "passes_filters": not reasons,
            "reject_reason": ",".join(reasons),
        })
    return pd.DataFrame(rows, columns=_OBJ_COLS)


def _tag_columns(objects: pd.DataFrame, image_name: str, p: Params) -> None:
    if "image" not in objects.columns:
        objects.insert(0, "image", image_name)
    if p.condition and "condition" not in objects.columns:
        objects.insert(0, "condition", p.condition)
    if p.experiment and "experiment" not in objects.columns:
        objects.insert(0, "experiment", p.experiment)


def _summarise_cells(objects: pd.DataFrame, cells: pd.DataFrame) -> pd.DataFrame:
    """Add mitolysosome counts and the derived ratios to the per-cell table."""
    if not len(cells):
        return cells
    cells = cells.copy()

    counts, areas, med_ratio, n_cand, biggest = [], [], [], [], []
    for cid in cells["cell_id"]:
        if len(objects):
            sel = objects[objects["cell_id"] == cid]
            hit = sel[sel["is_mitolysosome"]]
            counts.append(int(len(hit)))
            areas.append(float(hit["area_um2"].sum()))
            med_ratio.append(float(hit["norm_ratio"].median()) if len(hit) else np.nan)
            n_cand.append(int(sel["passes_filters"].sum()))
            biggest.append(float(hit["area_um2"].max()) if len(hit) else np.nan)
        else:
            counts.append(0); areas.append(0.0); med_ratio.append(np.nan)
            n_cand.append(0); biggest.append(np.nan)

    cells["n_candidates"] = n_cand
    cells["n_mitolysosomes"] = counts
    cells["mitolysosome_area_um2"] = areas
    cells["mean_mitolysosome_area_um2"] = [
        a / c if c else np.nan for a, c in zip(areas, counts)
    ]
    cells["largest_mitolysosome_um2"] = biggest
    cells["median_norm_ratio_of_hits"] = med_ratio

    cells["mitolyso_area_per_mito_area_pct"] = (
        100.0 * cells["mitolysosome_area_um2"]
        / cells["mito_area_um2"].replace(0, np.nan)
    )
    cells["mitolyso_per_100um2_cell"] = (
        100.0 * cells["n_mitolysosomes"] / cells["cell_area_um2"].replace(0, np.nan)
    )
    cells["mitolyso_area_per_cell_area_pct"] = (
        100.0 * cells["mitolysosome_area_um2"]
        / cells["cell_area_um2"].replace(0, np.nan)
    )
    cells["mito_area_per_cell_area_pct"] = (
        100.0 * cells["mito_area_um2"] / cells["cell_area_um2"].replace(0, np.nan)
    )
    return cells


# --------------------------------------------------------------------------
# batch
# --------------------------------------------------------------------------

def analyze_folder(paths: List[str], p: Params, progress=None):
    """Run the pipeline over many files and concatenate the tables."""
    from .imageio import load_image

    obj_all, cell_all, warn_all = [], [], []
    for i, path in enumerate(paths):
        if progress is not None:
            progress(i, len(paths), path)
        try:
            img = load_image(path)
            res = analyze(img, p)
        except Exception as exc:  # noqa: BLE001
            warn_all.append(f"{path}: {exc}")
            continue
        obj_all.append(res.objects)
        cell_all.append(res.cells)
        warn_all += [f"{res.image_name}: {w}" for w in res.warnings]

    objects = pd.concat(obj_all, ignore_index=True) if obj_all else pd.DataFrame()
    cells = pd.concat(cell_all, ignore_index=True) if cell_all else pd.DataFrame()
    return objects, cells, warn_all
