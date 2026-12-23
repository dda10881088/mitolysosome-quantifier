"""Image loading for the mitolysosome quantifier.

Supports Zeiss .czi (via pylibCZIrw or czifile) and ordinary TIFF stacks.
Everything is normalised to a single container: ``LoadedImage``.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

import numpy as np


@dataclass
class LoadedImage:
    """A single-plane, multi-channel image.

    data           : (C, Y, X) float32 array
    pixel_size_um  : microns per pixel (assumed square)
    channel_names  : one name per channel, best effort from metadata
    path           : source file
    """

    data: np.ndarray
    pixel_size_um: Optional[float]
    channel_names: List[str] = field(default_factory=list)
    path: str = ""

    @property
    def n_channels(self) -> int:
        return self.data.shape[0]

    @property
    def shape_yx(self):
        return self.data.shape[1], self.data.shape[2]

    @property
    def name(self) -> str:
        return os.path.basename(self.path) if self.path else "image"

    def channel(self, idx: int) -> np.ndarray:
        if not 0 <= idx < self.n_channels:
            raise IndexError(
                f"channel {idx} out of range; image has {self.n_channels} channels"
            )
        return self.data[idx]

    def guess_channel(self, *keywords: str) -> Optional[int]:
        """Return the index of the first channel whose name matches a keyword."""
        for i, nm in enumerate(self.channel_names):
            low = nm.lower()
            for kw in keywords:
                if kw.lower() in low:
                    return i
        return None

    def auto_assign_channels(self) -> Tuple[int, int]:
        """Best guess at (green, red) channel indices.

        Uses the dye name first, then the recorded excitation wavelength.
        Emission filter numbers are deliberately ignored — a green channel
        detected through "BP 490-555" would otherwise look like a 555 line.
        """
        green_dyes = ("egfp", "gfp", "alexa 488", "fitc", "green")
        red_dyes = (
            "scarlet", "mcherry", "rhodamine", "dsred", "rfp", "tdtomato",
            "mkate", "texas", "alexa 568", "alexa 555", "cy3",
        )
        g = r = None
        for i, nm in enumerate(self.channel_names):
            low = nm.lower()
            if g is None and any(d in low for d in green_dyes):
                g = i
            if r is None and any(d in low for d in red_dyes):
                r = i

        if g is None or r is None:
            ex = []
            for nm in self.channel_names:
                m = re.search(r"ex\s*(\d{3})", nm.lower())
                ex.append(int(m.group(1)) if m else None)
            if any(e is not None for e in ex):
                if g is None:
                    cands = [(abs(e - 488), i) for i, e in enumerate(ex) if e]
                    g = min(cands)[1] if cands else None
                if r is None:
                    cands = [
                        (min(abs(e - 561), abs(e - 555), abs(e - 594)), i)
                        for i, e in enumerate(ex)
                        if e and i != g
                    ]
                    r = min(cands)[1] if cands else None

        if g is None:
            g = 0
        if r is None:
            r = 1 if self.n_channels > 1 else 0
        if g == r and self.n_channels > 1:
            r = 1 - g
        return int(g), int(r)


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def _collapse_extra_dims(arr: np.ndarray, axes: str) -> np.ndarray:
    """Reduce an array with named axes down to (C, Y, X).

    Z and T are max-projected if present with size > 1 (the assay is
    single-plane, but this keeps stray dimensions from breaking the load).
    Singleton axes are dropped.
    """
    axes = axes.upper()
    # drop singleton non-CYX axes
    keep = []
    for i, ax in enumerate(axes):
        if ax in "CYX":
            keep.append(i)
        elif arr.shape[i] == 1:
            arr = arr.take(0, axis=i)
            axes = axes[:i] + axes[i + 1:]
            return _collapse_extra_dims(arr, axes)
    # project remaining Z / T
    for i, ax in enumerate(axes):
        if ax not in "CYX":
            arr = arr.max(axis=i)
            axes = axes[:i] + axes[i + 1:]
            return _collapse_extra_dims(arr, axes)
    # reorder to CYX
    if "C" not in axes:
        arr = arr[np.newaxis, ...]
        axes = "C" + axes
    order = [axes.index("C"), axes.index("Y"), axes.index("X")]
    return np.transpose(arr, order)


def _scaling_from_czi_metadata(md) -> Optional[float]:
    """Pull X pixel size (in microns) out of CZI metadata."""
    # pylibCZIrw returns a dict; czifile returns an XML string
    try:
        if isinstance(md, dict):
            items = md["ImageDocument"]["Metadata"]["Scaling"]["Items"]["Distance"]
            if isinstance(items, dict):
                items = [items]
            for it in items:
                if it.get("Id") == "X":
                    return float(it["Value"]) * 1e6  # metres -> microns
        else:
            m = re.search(
                r'<Distance\s+Id="X">\s*<Value>([0-9.eE+-]+)</Value>', str(md)
            )
            if m:
                return float(m.group(1)) * 1e6
    except Exception:
        pass
    return None


def _channel_names_from_czi_metadata(md, n_channels: int) -> List[str]:
    names: List[str] = []
    try:
        if isinstance(md, dict):
            ch = md["ImageDocument"]["Metadata"]["Information"]["Image"]["Dimensions"][
                "Channels"
            ]["Channel"]
            if isinstance(ch, dict):
                ch = [ch]
            for c in ch:
                names.append(
                    c.get("@Name") or c.get("Name") or c.get("@Id") or c.get("Id") or ""
                )
        else:
            names = re.findall(r'<Channel[^>]*Name="([^"]+)"', str(md))
    except Exception:
        names = []
    names = [n for n in names if n]
    while len(names) < n_channels:
        names.append(f"Ch{len(names) + 1}")
    return names[:n_channels]


# --------------------------------------------------------------------------
# readers
# --------------------------------------------------------------------------

def _read_czi_pylibczirw(path: str) -> Optional[LoadedImage]:
    try:
        from pylibCZIrw import czi as pyczi
    except Exception:
        return None
    try:
        with pyczi.open_czi(path) as doc:
            bbox = doc.total_bounding_rectangle  # (x, y, w, h)
            box = doc.total_bounding_box
            n_c = box.get("C", (0, 1))[1] - box.get("C", (0, 1))[0]
            n_c = max(int(n_c), 1)
            z_range = box.get("Z", (0, 1))
            n_z = max(int(z_range[1] - z_range[0]), 1)
            planes = []
            for c in range(n_c):
                if n_z > 1:
                    stack = [
                        np.squeeze(
                            doc.read(plane={"C": c, "Z": z, "T": 0}, roi=bbox)
                        )
                        for z in range(n_z)
                    ]
                    planes.append(np.max(np.stack(stack, 0), axis=0))
                else:
                    planes.append(
                        np.squeeze(doc.read(plane={"C": c, "Z": 0, "T": 0}, roi=bbox))
                    )
            data = np.stack(planes, 0).astype(np.float32)
            md = doc.metadata
        return LoadedImage(
            data=data,
            pixel_size_um=_scaling_from_czi_metadata(md),
            channel_names=_channel_names_from_czi_metadata(md, data.shape[0]),
            path=path,
        )
    except Exception:
        return None


def _read_czi_czifile(path: str) -> Optional[LoadedImage]:
    try:
        import czifile
    except Exception:
        return None
    try:
        with czifile.CziFile(path) as f:
            arr = np.squeeze(f.asarray())
            axes = "".join(a for a, s in zip(f.axes, f.shape) if s > 1)
            md = f.metadata()
        data = _collapse_extra_dims(arr, axes).astype(np.float32)
        return LoadedImage(
            data=data,
            pixel_size_um=_scaling_from_czi_metadata(md),
            channel_names=_channel_names_from_czi_metadata(md, data.shape[0]),
            path=path,
        )
    except Exception:
        return None


def _guess_axes(arr: np.ndarray) -> str:
    """Best-effort axis labels for an array with no usable metadata."""
    if arr.ndim == 2:
        return "YX"
    if arr.ndim == 3:
        # the channel axis is the small one; Y and X are the big ones
        c_ax = int(np.argmin(arr.shape))
        labels = []
        yx = iter("YX")
        for i in range(3):
            labels.append("C" if i == c_ax else next(yx))
        return "".join(labels)
    return "TCZYX"[-arr.ndim:]


def _lsm_channel_names(md) -> List[str]:
    """Channel labels for a Zeiss .lsm, from the per-track dye and laser line.

    The raw ChannelColors names are useless ("Ch2-T1"), but every track
    records its DyeName, emission filter and excitation wavelength, which
    is what actually identifies the channel.
    """
    names: List[str] = []
    try:
        tracks = md["ScanInformation"]["Tracks"]
        for tr in tracks:
            if not tr.get("Acquire", 1):
                continue
            ex = ""
            for ill in tr.get("IlluminationChannels", []):
                if ill.get("Acquire", 1) is not None:
                    ex = f"{float(ill.get('Wavelength', 0)):.0f}"
                    break
            for dc in tr.get("DetectionChannels", []):
                if not dc.get("Acquire", 1):
                    continue
                dye = dc.get("DyeName", "") or dc.get("ChannelName", "")
                filt = dc.get("FilterName", "")
                names.append(f"{dye} (ex {ex}, {filt})".strip())
    except Exception:
        return []
    return names


def _read_tiff(path: str) -> LoadedImage:
    import tifffile

    with tifffile.TiffFile(path) as tf:
        arr = tf.asarray()
        axes = getattr(tf.series[0], "axes", "")
        pixel_size = None
        lsm_names: List[str] = []
        if getattr(tf, "is_lsm", False):
            md = tf.lsm_metadata or {}
            vx = md.get("VoxelSizeX")
            if vx:
                pixel_size = float(vx) * 1e6  # metres -> microns
            lsm_names = _lsm_channel_names(md)
        if pixel_size is None:
            try:
                page = tf.pages[0]
                unit = page.tags.get("ResolutionUnit")
                xres = page.tags.get("XResolution")
                if xres is not None:
                    num, den = xres.value
                    if num:
                        per_unit = den / num  # unit per pixel
                        # ImageJ writes the real unit in the description
                        desc = page.tags.get("ImageDescription")
                        txt = desc.value if desc is not None else ""
                        if "unit=micron" in txt or "unit=um" in txt or "unit=µm" in txt:
                            pixel_size = float(per_unit)
                        elif unit is not None and unit.value == 3:  # centimetre
                            pixel_size = float(per_unit) * 1e4
            except Exception:
                pixel_size = None

    arr = np.squeeze(arr)
    axes = "".join(a for a in axes if a not in "S")
    if len(axes) != arr.ndim:
        axes = _guess_axes(arr)
    data = _collapse_extra_dims(arr, axes).astype(np.float32)
    names = lsm_names if len(lsm_names) == data.shape[0] else [
        f"Ch{i + 1}" for i in range(data.shape[0])
    ]
    return LoadedImage(
        data=data,
        pixel_size_um=pixel_size,
        channel_names=names,
        path=path,
    )


SUPPORTED_EXTENSIONS = (".czi", ".tif", ".tiff", ".lsm", ".png")


def load_image(path: str) -> LoadedImage:
    """Load any supported image file into a (C, Y, X) container."""
    ext = os.path.splitext(path)[1].lower()
    if ext == ".czi":
        for reader in (_read_czi_pylibczirw, _read_czi_czifile):
            img = reader(path)
            if img is not None:
                return img
        raise IOError(
            f"Could not read {path}. Install pylibCZIrw or czifile "
            "(pip install pylibCZIrw czifile), or export the file as TIFF."
        )
    return _read_tiff(path)


def list_images(folder: str) -> List[str]:
    """All supported image files in a folder, sorted."""
    out = []
    for fn in sorted(os.listdir(folder)):
        if fn.startswith("."):
            continue
        if fn.lower().endswith(SUPPORTED_EXTENSIONS):
            out.append(os.path.join(folder, fn))
    return out
