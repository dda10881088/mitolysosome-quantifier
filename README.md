# Mitolysosome quantifier

A napari GUI for quantifying mitolysosomes from the tandem
COX8 MTS–EGFP–mScarlet3 reporter.

A mitolysosome is **mScarlet3-positive, EGFP-negative** — the lysosomal
lumen quenches EGFP while mScarlet3 survives. The tool finds those regions,
measures them, and writes per-object and per-cell tables.

---

## Install — Windows

1. Install **Python 3.12** from <https://www.python.org/downloads/windows/>.
   On the installer's first screen, tick **"Add python.exe to PATH"** before
   clicking Install. (3.11 also works. Avoid the newest release — prebuilt
   Qt wheels lag behind it, and pip then tries to compile Qt from source.)
2. Right-click the zip → **Extract All**. Extract it, don't just open it:
   Windows lets you browse inside a zip without unpacking, and scripts run
   from there fail confusingly.
3. Open the extracted `mitolyso` folder and double-click
   **`INSTALL_windows.bat`**. It builds a private environment in the folder
   and installs everything. A few minutes, once.
4. Double-click **`RUN_windows.bat`** to start. napari takes 10–20 s to
   appear. Leave the black console window open while you work.

You can also drag a folder of images onto `RUN_windows.bat` to open it
directly. Nothing is installed system-wide — deleting the folder removes
everything.

If Windows SmartScreen blocks the .bat file: **More info → Run anyway**.
If your Desktop is redirected into OneDrive, that is fine, but a
never-synced folder (e.g. `C:\Analysis\`) is faster and avoids OneDrive
locking files mid-write.

## Install — Mac

No Terminal commands and no Python needed.

1. On GitHub, click **Code → Download ZIP**, then double-click the zip to unpack it.
2. Double-click **`INSTALL_mac.command`**. The first time, macOS blocks it
   because it is not signed by a registered Apple developer. Click **Done**, open
   **System Settings → Privacy & Security**, scroll down and click
   **Open Anyway**. This is needed only once.
3. A window shows the progress. It downloads several hundred MB, so allow
   10 minutes or more on a slow connection. When it finishes, Finder
   shows **Mitolysosome Quantifier**. Double-click it to start; drag it to the
   Dock to keep it handy. The downloaded folder can then be deleted.

If macOS asks whether the app may access your Desktop, Documents or Dropbox,
click **Allow**, or it cannot open your images.

To update, download again and repeat step 2. To uninstall, delete the app from
the `Applications` folder inside your home folder, and
`~/Library/Application Support/MitolysosomeQuantifier`.

## Install — Linux, or Mac from the command line

```bash
cd mitolyso
python3.12 -m venv .venv && source .venv/bin/activate   # Python 3.12 recommended
pip install -r requirements.txt
python run_mitolyso.py                          # empty viewer
python run_mitolyso.py ~/Desktop/mitoQC         # or open a folder directly
```

napari opens with the control panel docked on the right.

---

## How it works

**1. Cells.** Only the two reporter channels are imaged, so there is no
bright-field or whole-cell marker; cells are outlined from the reporter
signal itself (blur on a cell-sized scale → loose threshold → close → fill
the nucleus → dilate to the margin → split touching cells on the distance
transform). Untransfected cells are invisible in both channels and are
therefore excluded automatically.

The cell footprint is deliberately much larger than the mitochondrial
footprint. Mitochondria occupy ~10% of the frame here, and mitolysosomes
often sit away from the tubular network — an early version of this tool
that traced the network lost 9 of 14 obvious mitolysosomes that way.

**2. Per-cell thresholds and background.** Mitochondrial and EGFP
thresholds are computed inside each cell separately, so transfection level
does not shift the result. Background is a median/MAD estimate, which
correctly returns zero on your data (the LSM700 offset clips true
background to a hard 0, and a mean would report ~80 counts of nothing).

**3. The colour statistic.** Both channels are smoothed identically, then
divided by that cell's own intact-network mean, so an intact mitochondrion
reads 1 in both channels whatever the cell's expression. The two channels
are then combined into one number per pixel. Three choices:

| statistic | mitolysosome | notes |
|---|---|---|
| `difference index (R−G)/(R+G)` | high (→ +1) | **default**; bounded, cannot blow up |
| `ratio EGFP/mScarlet3` | low (→ 0) | monotonic transform of the index |
| `difference R−G` | high | intensity-weighted: bright objects score higher |

After per-cell normalisation the index and the ratio are *the same
classifier* — index > c is exactly ratio < (1−c)/(1+c) — and they give
identical object lists on your data. Pick whichever you prefer to report.

**4. Detection — no shape criterion.** Mitolysosomes are the connected
regions of the mitochondrial mask whose statistic passes the cutoff. There
is no circularity or blob filter, because engulfed material is not
reliably punctate. (A punctate-only detector is available under
*Detection → blob* if you ever want to match a published
punctum-counting protocol.)

Two non-shape cleanups apply. `Min quenched core score` requires each
object to contain nearly-fully-quenched pixels — this is what stops the
slightly EGFP-poor rim of every tubule (the red PSF is wider than the
green one) from being counted, and it is a criterion on colour, not form.
`Min object area` removes single-pixel noise.

---

## Choosing the cutoff — the part that matters

Everything else is mechanical. This is the judgement call, so the GUI is
built around making it visible:

- The **histogram** shows the statistic for every mitochondrial pixel. It
  is bimodal: an intact-network mode, a trough, and a quenched mode piled
  up at the top of the scale. The cutoff belongs in the trough.
- The **slider** re-segments in ~0.3 s, so you can watch objects appear and
  disappear on the image while you move it.
- **QC gallery** shows each called object as EGFP / mScarlet3 / merge on a
  *shared* brightness scale. A real mitolysosome is a red object with a
  hole in the green row at the same place. (A shared scale matters: with
  per-channel autoscaling, an object with equal green and red looks
  convincingly magenta.)
- **Suggest (this image)** finds the trough — and returns *nothing* if the
  image has no separate quenched mode. That is deliberate. Otsu would
  always return a number, and on a control image it splits the healthy
  network in half, inflating the baseline exactly where you least want it.
- **Calibrate over folder** pools every image, which is how the cutoff
  should actually be fixed: one value, applied unchanged to every
  condition.

**The best calibration is a bafilomycin A1 (or chloroquine) control.**
Run it through and set the cutoff where its count drops to its floor; that
is an empirical false-positive rate rather than an opinion. Without one,
the cutoff is defensible but arbitrary, and you should report the value
and show that your conclusion survives a range of it.

---

## Outputs

`Run whole folder and save…` writes:

| file | contents |
|---|---|
| `all_objects.csv` | one row per mitolysosome: area, axes, both channel intensities, all three statistics, cell id |
| `all_cells.csv` | one row per cell: areas, thresholds, counts, and the derived readouts |
| `summary_by_condition.csv` | per-image means, then mean ± SD across images per condition |
| `<image>_overlay.png` | the merge with every called object **outlined and numbered**, cells outlined in blue and named, 10 µm scale bar |
| `<image>_gallery.png` | per-object montage (EGFP / mScarlet3 / merge), each column tagged `#id  score` |
| `params.json` | every setting used — keep it with the results |

**Verifying the quantification.** The number beside each outline in the
overlay is the object's `object_id`, the same id as in `all_objects.csv`.
So any object on the picture can be looked up to see its area, both
channel intensities and its score, and any surprising row in the table can
be found on the image. The outline drawn is the actual segmented boundary
— the one the area was measured from — not a fixed-radius circle, so a bad
boundary is visible rather than hidden. The gallery columns carry the same
ids.

Per-cell readouts, all reported so you can see what drives an effect:

- `n_mitolysosomes`, `mitolysosome_area_um2`
- `mitolyso_area_per_mito_area_pct` — the usual mitophagy index
- `mitolyso_per_100um2_cell`, `mitolyso_area_per_cell_area_pct`
- `mito_area_per_cell_area_pct` — the denominator, on its own

Watch that last one. As mitophagy proceeds the mitochondrial mass falls,
which inflates `mitolyso_area_per_mito_area_pct` on its own; if mito mass
is flat across conditions, the index is safe to interpret.

`condition` is parsed from the leading non-numeric words of the filename
(`LG H 6_59.lsm` → `LG H`), and can be overwritten in the CSV.

---

## Statistics

`summary_by_condition.csv` averages cells within an image first, then
images within a condition, and reports n as **images, not cells**. Cells
sharing a field are not independent samples. For publication do the same
one level up: mean per biological replicate, n = replicates. The per-cell
CSV carries `experiment` / `condition` / `image` / `cell_id` on every row
so you can do a nested model without reshaping anything.

---

## Known limits

- **Single focal plane.** Counts per cell are a 3D quantity sampled in 2D;
  the number you get depends partly on where you focused. Area *ratios* are
  much more robust to this than counts, because numerator and denominator
  come from the same plane. A short z-stack would make counts interpretable.
- **Quenching is graded.** EGFP pKa ≈ 6.0, so an incompletely acidified
  mitolysosome is dim-green, not black. The cutoff decides where "dim"
  becomes "negative"; there is no threshold-free answer.
- **No single-colour controls in this dataset.** Bleed-through is assumed
  zero, which your acquisition metadata supports: the two tracks are
  sequential, EGFP is collected at 488 ex / BP 490–555, mScarlet3 at
  555 ex / LP 560. mScarlet3 emission is blocked by the green emission
  filter, and EGFP is essentially not excited at 555. Correction
  coefficients are available under *Advanced* if you ever measure them.
- **Tandem cleavage.** Free mScarlet3 from a proteolysed reporter is
  indistinguishable from a mitolysosome by imaging alone; a western blot is
  the only check.
- Cell outlines from the reporter signal are approximate. If you ever add
  a whole-cell or bright-field channel, switch *Cells from* to `cellpose`.

---

## Files

```
mitolyso/
  imageio.py    image loading; .lsm/.czi/.tif, pixel size and channel identity from metadata
  analysis.py   the pipeline; Params, analyze(), Result
  gallery.py    QC montages and overlays
  gui.py        the napari dock widget
run_mitolyso.py launcher
```

The engine is usable without the GUI:

```python
from mitolyso.imageio import load_image
from mitolyso.analysis import Params, analyze

img = load_image("LG H 6_59.lsm")
g, r = img.auto_assign_channels()
res = analyze(img, Params(green_channel=g, red_channel=r, ratio_cutoff=0.5))
res.objects.to_csv("objects.csv", index=False)
res.reclassify(0.6)          # re-segment at a different cutoff, no reload
```
