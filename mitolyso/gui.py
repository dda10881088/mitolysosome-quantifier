"""napari dock widget for mitolysosome quantification.

Design principle: the image processing runs once per image, and the
classification cutoff re-segments from a cached statistic image.  Moving
the cutoff is therefore fast, and the histogram, the counts and the
on-image outlines all update together — which is what makes it possible
to *choose* a cutoff rather than accept a default.
"""

from __future__ import annotations

import os
import traceback
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QGroupBox,
    QHBoxLayout, QLabel, QMessageBox, QProgressDialog, QPushButton,
    QScrollArea, QSlider, QSpinBox, QTabWidget, QVBoxLayout, QWidget,
)

from .analysis import (
    CELL_SOURCES, DETECTION_METHODS, RATIO_MODES, STATISTICS, THRESHOLD_METHODS,
    Params, Result, analyze, default_cutoff, statistic_is_above,
    suggest_cutoff, suggest_cutoff_pooled,
)
from .gallery import object_gallery, overlay_image
from .imageio import list_images, load_image


class ScoreHistogram(QWidget):
    """Histogram of the colour statistic with the cutoff drawn on."""

    def __init__(self):
        super().__init__()
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure

        self.fig = Figure(figsize=(3.6, 1.9), tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.ax = self.fig.add_subplot(111)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.canvas)

    def plot(self, values, cutoff: float, label: str, above: bool) -> None:
        self.ax.clear()
        vals = np.asarray(values, dtype=float)
        vals = vals[np.isfinite(vals)]
        if vals.size:
            lo, hi = np.percentile(vals, 0.2), np.percentile(vals, 99.98)
            bins = np.linspace(min(lo, cutoff), max(hi, cutoff), 90)
            self.ax.hist(vals, bins=bins, color="#8a8a8a", edgecolor="none")
            sel = vals > cutoff if above else vals < cutoff
            self.ax.hist(vals[sel], bins=bins, color="#e6c000", edgecolor="none")
            self.ax.set_yscale("log")
        self.ax.axvline(cutoff, color="#d02020", lw=1.2)
        self.ax.set_xlabel(label, fontsize=7)
        self.ax.set_ylabel("pixels (log)", fontsize=7)
        self.ax.tick_params(labelsize=6)
        self.canvas.draw_idle()


class MitoLysoWidget(QWidget):
    def __init__(self, viewer):
        super().__init__()
        self.viewer = viewer
        self.paths: List[str] = []
        self.index: int = -1
        self.result: Optional[Result] = None
        self.w: Dict[str, QWidget] = {}
        self._updating = False

        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)

        files = QGroupBox("Images")
        fl = QVBoxLayout(files)
        row = QHBoxLayout()
        b_file = QPushButton("Open file…")
        b_file.clicked.connect(self._open_file)
        b_dir = QPushButton("Open folder…")
        b_dir.clicked.connect(self._open_folder)
        row.addWidget(b_file)
        row.addWidget(b_dir)
        fl.addLayout(row)
        self.combo_file = QComboBox()
        self.combo_file.currentIndexChanged.connect(self._select_index)
        fl.addWidget(self.combo_file)
        self.lbl_meta = QLabel("no image loaded")
        self.lbl_meta.setWordWrap(True)
        self.lbl_meta.setStyleSheet("color:#999;font-size:10px;")
        fl.addWidget(self.lbl_meta)
        root.addWidget(files)

        tabs = QTabWidget()
        tabs.addTab(self._scroll(self._tab_main()), "Main")
        tabs.addTab(self._scroll(self._tab_detection()), "Detection")
        tabs.addTab(self._scroll(self._tab_advanced()), "Advanced")
        root.addWidget(tabs, 1)

        self.btn_run = QPushButton("Analyse this image")
        self.btn_run.clicked.connect(self.run_current)
        root.addWidget(self.btn_run)

        cut = QGroupBox("Cutoff")
        cl = QVBoxLayout(cut)
        self.hist = ScoreHistogram()
        cl.addWidget(self.hist)
        srow = QHBoxLayout()
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(-100, 100)
        self.slider.setValue(50)
        self.slider.valueChanged.connect(self._cutoff_changed)
        self.lbl_cut = QLabel("0.50")
        self.lbl_cut.setMinimumWidth(40)
        srow.addWidget(self.slider, 1)
        srow.addWidget(self.lbl_cut)
        cl.addLayout(srow)
        brow = QHBoxLayout()
        b_sug = QPushButton("Suggest (this image)")
        b_sug.setToolTip(
            "Find the valley between the intact-network mode and the "
            "quenched mode. Returns nothing if this image has no separate "
            "quenched population — which is the honest answer for a control."
        )
        b_sug.clicked.connect(self._suggest_here)
        b_cal = QPushButton("Calibrate over folder…")
        b_cal.setToolTip(
            "Pool the statistic over every image in the folder and take the "
            "valley of the combined histogram. This is the right way to fix "
            "one cutoff for a whole experiment."
        )
        b_cal.clicked.connect(self._calibrate_folder)
        brow.addWidget(b_sug)
        brow.addWidget(b_cal)
        cl.addLayout(brow)
        self.lbl_counts = QLabel("—")
        self.lbl_counts.setStyleSheet("font-weight:bold;")
        self.lbl_counts.setWordWrap(True)
        cl.addWidget(self.lbl_counts)
        root.addWidget(cut)

        out = QGroupBox("Output")
        ol = QVBoxLayout(out)
        r1 = QHBoxLayout()
        b_gal = QPushButton("QC gallery")
        b_gal.setToolTip(
            "Montage of individual objects (EGFP / mScarlet3 / merge) so you "
            "can check the cutoff calls the objects you would call."
        )
        b_gal.clicked.connect(self._show_gallery)
        b_save = QPushButton("Save this image…")
        b_save.clicked.connect(self._save_current)
        r1.addWidget(b_gal)
        r1.addWidget(b_save)
        ol.addLayout(r1)
        b_batch = QPushButton("Run whole folder and save…")
        b_batch.clicked.connect(self._run_batch)
        ol.addWidget(b_batch)
        self.lbl_status = QLabel("")
        self.lbl_status.setWordWrap(True)
        self.lbl_status.setStyleSheet("color:#999;font-size:10px;")
        ol.addWidget(self.lbl_status)
        root.addWidget(out)

    # -- helpers ---------------------------------------------------------
    @staticmethod
    def _scroll(inner: QWidget) -> QScrollArea:
        sa = QScrollArea()
        sa.setWidgetResizable(True)
        sa.setWidget(inner)
        return sa

    def _num(self, key, val, lo, hi, step, dec=3, tip=""):
        sb = QDoubleSpinBox()
        sb.setRange(lo, hi); sb.setSingleStep(step); sb.setDecimals(dec)
        sb.setValue(val)
        if tip:
            sb.setToolTip(tip)
        self.w[key] = sb
        return sb

    def _int(self, key, val, lo, hi, tip=""):
        sb = QSpinBox()
        sb.setRange(lo, hi); sb.setValue(val)
        if tip:
            sb.setToolTip(tip)
        self.w[key] = sb
        return sb

    def _combo(self, key, items, val, tip=""):
        cb = QComboBox(); cb.addItems(items)
        if val in items:
            cb.setCurrentText(val)
        if tip:
            cb.setToolTip(tip)
        self.w[key] = cb
        return cb

    def _check(self, key, val, tip=""):
        cb = QCheckBox(); cb.setChecked(val)
        if tip:
            cb.setToolTip(tip)
        self.w[key] = cb
        return cb

    # -- tabs -------------------------------------------------------------
    def _tab_main(self) -> QWidget:
        page = QWidget()
        f = QFormLayout(page)
        f.addRow("EGFP channel", self._int("green_channel", 0, 0, 9))
        f.addRow("mScarlet3 channel", self._int("red_channel", 1, 0, 9))
        f.addRow("Pixel size µm (0 = metadata)",
                 self._num("pixel_size_um", 0.0, 0.0, 10.0, 0.01, 4,
                           "Leave at 0 to use the value stored in the file."))
        f.addRow("Cells from",
                 self._combo("cell_source", CELL_SOURCES, "reporter signal",
                             "With only the two reporter channels imaged, the "
                             "reporter signal is the only cell outline "
                             "available. Cellpose is better when a whole-cell "
                             "or bright-field channel exists."))
        f.addRow("Min cell area µm²", self._num("min_cell_area_um2", 100.0, 0, 1e5, 10, 1))
        stat = self._combo(
            "statistic", STATISTICS, "difference index (R-G)/(R+G)",
            "After per-cell normalisation the index and the ratio are "
            "monotonic transforms of one another and give identical calls; "
            "the index is bounded so it is better behaved. The plain "
            "difference is intensity-weighted and does differ.",
        )
        stat.currentTextChanged.connect(self._statistic_changed)
        f.addRow("Colour statistic", stat)
        f.addRow("Normalisation",
                 self._combo("ratio_mode", RATIO_MODES, "normalized (per-cell)",
                             "Per-cell normalisation divides each channel by "
                             "that cell's own intact-network mean, so one "
                             "cutoff is valid in a dim and a bright cell."))
        c = self._combo("condition", [""], ""); c.setEditable(True)
        f.addRow("Condition label", c)
        e = self._combo("experiment", [""], ""); e.setEditable(True)
        f.addRow("Experiment label", e)
        return page

    def _tab_detection(self) -> QWidget:
        p = Params()
        page = QWidget()
        f = QFormLayout(page)
        f.addRow("Detection method",
                 self._combo("detection_method", DETECTION_METHODS, p.detection_method,
                             "The colour statistic imposes no shape "
                             "criterion, so non-punctate mitolysosomes are "
                             "kept. The blob method finds round puncta only."))
        f.addRow("Min object area µm²", self._num("min_area_um2", p.min_area_um2, 0, 100, 0.01, 3))
        f.addRow("Max object area µm² (0=off)", self._num("max_area_um2", p.max_area_um2, 0, 1000, 0.5, 2))
        f.addRow("Min quenched core score",
                 self._num("min_peak_score", p.min_peak_score, -2, 2, 0.05, 2,
                           "Each object must contain pixels that are close to "
                           "fully quenched. This is what keeps the slightly "
                           "EGFP-poor rim of every tubule from being counted, "
                           "without imposing a shape filter."))
        f.addRow("Statistic smoothing µm", self._num("ratio_smooth_um", p.ratio_smooth_um, 0, 2, 0.02, 3,
                                                     "Both channels are blurred by this amount before "
                                                     "combining, to average down photon noise."))
        f.addRow("Opening radius px (0=off)", self._int("open_radius_px", p.open_radius_px, 0, 10))
        f.addRow("Min circularity (0=off)", self._num("min_circularity", p.min_circularity, 0, 1, 0.05, 2,
                                                      "Leave at 0. Mitolysosomes are not reliably round."))
        f.addRow("Min mScarlet3 SNR", self._num("min_red_snr", p.min_red_snr, 0, 100, 0.5, 1))
        f.addRow("Exclude image border", self._check("exclude_image_border", True))
        f.addRow("Object must be in a cell", self._check("require_object_in_cell", True))
        f.addRow("Split touching objects", self._check("watershed_split", False))
        return page

    def _tab_advanced(self) -> QWidget:
        page = QWidget()
        f = QFormLayout(page)
        f.addRow("mScarlet3 threshold", self._combo("mito_threshold_method", THRESHOLD_METHODS, "otsu"))
        f.addRow("   manual value", self._num("mito_threshold_value", 0, 0, 1e6, 10, 1))
        f.addRow("   k (bg + k·SD)", self._num("mito_threshold_k", 3.0, 0, 50, 0.5, 1))
        f.addRow("EGFP threshold", self._combo("gfp_threshold_method", THRESHOLD_METHODS, "otsu"))
        f.addRow("   manual value", self._num("gfp_threshold_value", 0, 0, 1e6, 10, 1))
        f.addRow("   k (bg + k·SD)", self._num("gfp_threshold_k", 3.0, 0, 50, 0.5, 1))
        f.addRow("Dilate EGFP mask (px)", self._int("gfp_dilate_px", 1, 0, 20))
        f.addRow("Segmentation blur σ (px)", self._num("seg_blur_sigma", 0.8, 0, 10, 0.1, 2))
        f.addRow("Median filter (px, 0=off)", self._int("median_filter_px", 0, 0, 15))
        f.addRow("Subtract background", self._check("subtract_background", True))
        f.addRow("Bleed EGFP → mScarlet3",
                 self._num("bleed_green_into_red", 0.0, 0, 1, 0.01, 3,
                           "Fraction of EGFP signal appearing in the red "
                           "channel. With sequential track scanning this is "
                           "normally 0."))
        f.addRow("Bleed mScarlet3 → EGFP", self._num("bleed_red_into_green", 0.0, 0, 1, 0.01, 3))
        f.addRow("Cellpose model", self._combo("cellpose_model", ["cyto3", "cyto2", "cyto", "nuclei"], "cyto3"))
        f.addRow("Cellpose diameter (0=auto)", self._num("cellpose_diameter", 0.0, 0, 1000, 5, 1))
        return page

    # -- params ------------------------------------------------------------
    def params(self) -> Params:
        p = Params()
        for key, widget in self.w.items():
            if isinstance(widget, QDoubleSpinBox):
                setattr(p, key, float(widget.value()))
            elif isinstance(widget, QSpinBox):
                setattr(p, key, int(widget.value()))
            elif isinstance(widget, QComboBox):
                setattr(p, key, widget.currentText())
            elif isinstance(widget, QCheckBox):
                setattr(p, key, bool(widget.isChecked()))
        p.ratio_cutoff = self.slider.value() / 100.0
        return p

    def _statistic_changed(self, stat: str):
        """Slider range and default follow the statistic's own scale."""
        self._updating = True
        if stat.startswith("ratio"):
            self.slider.setRange(0, 200)
        elif stat.startswith("difference index"):
            self.slider.setRange(-100, 100)
        else:
            self.slider.setRange(-200, 200)
        self.slider.setValue(int(round(default_cutoff(stat) * 100)))
        self.lbl_cut.setText(f"{self.slider.value() / 100:.2f}")
        self._updating = False
        if self.result is not None:
            self.run_current()

    # -- files -------------------------------------------------------------
    def _open_file(self):
        fn, _ = QFileDialog.getOpenFileName(
            self, "Open image", "",
            "Images (*.czi *.lsm *.tif *.tiff *.png);;All files (*)")
        if fn:
            self._set_paths([fn])

    def _open_folder(self):
        d = QFileDialog.getExistingDirectory(self, "Open folder")
        if not d:
            return
        paths = list_images(d)
        if not paths:
            QMessageBox.warning(self, "No images", "No supported images in that folder.")
            return
        self._set_paths(paths)

    def _set_paths(self, paths: List[str]):
        self.paths = paths
        self.combo_file.blockSignals(True)
        self.combo_file.clear()
        self.combo_file.addItems([os.path.basename(p) for p in paths])
        self.combo_file.blockSignals(False)
        self.index = 0
        self.combo_file.setCurrentIndex(0)
        self._select_index(0)

    def _select_index(self, i: int):
        if not self.paths or not 0 <= i < len(self.paths):
            return
        self.index = i
        try:
            img = load_image(self.paths[i])
        except Exception as exc:  # noqa: BLE001
            self.lbl_meta.setText(f"could not read: {exc}")
            return
        g, r = img.auto_assign_channels()
        self.w["green_channel"].setValue(g)
        self.w["red_channel"].setValue(r)
        px = img.pixel_size_um
        head = f"{img.data.shape[1]}×{img.data.shape[2]}, {img.n_channels} ch"
        head += f", {px * 1000:.0f} nm/px" if px else ", no pixel size in metadata"
        self.lbl_meta.setText(head + "\n" + " | ".join(img.channel_names))
        self._show_channels(img, g, r)

    def _show_channels(self, img, g: int, r: int):
        for name in ("EGFP", "mScarlet3"):
            if name in self.viewer.layers:
                del self.viewer.layers[name]
        self.viewer.add_image(img.channel(g), name="EGFP",
                              colormap="green", blending="additive")
        self.viewer.add_image(img.channel(r), name="mScarlet3",
                              colormap="magenta", blending="additive")

    # -- run ----------------------------------------------------------------
    def run_current(self):
        if not self.paths:
            QMessageBox.information(self, "No image", "Open an image first.")
            return
        p = self.params()
        try:
            img = load_image(self.paths[self.index])
            self.lbl_status.setText("analysing…")
            self.repaint()
            self.result = analyze(img, p)
        except Exception as exc:  # noqa: BLE001
            QMessageBox.critical(self, "Analysis failed",
                                 f"{exc}\n\n{traceback.format_exc()}")
            self.lbl_status.setText("failed")
            return
        self._show_channels(img, p.green_channel, p.red_channel)
        self._refresh_layers()
        self._refresh_stats()
        self.lbl_status.setText("\n".join(self.result.warnings) or "done")

    def _cutoff_changed(self, v: int):
        self.lbl_cut.setText(f"{v / 100:.2f}")
        if self.result is None or self._updating:
            return
        self.result.reclassify(v / 100.0)
        self._refresh_layers()
        self._refresh_stats()

    def _refresh_layers(self):
        res = self.result
        if res is None:
            return
        for name, data, vis in (("cells", res.cell_labels, False),
                                ("mitolysosomes", res.object_labels, True)):
            if name in self.viewer.layers:
                self.viewer.layers[name].data = data.astype(np.int32)
            else:
                lay = self.viewer.add_labels(data.astype(np.int32), name=name)
                lay.opacity = 0.6 if name == "mitolysosomes" else 0.3
                lay.visible = vis

    def _refresh_stats(self):
        res = self.result
        if res is None:
            return
        p = res.params
        self.hist.plot(res.score_pixels(), p.ratio_cutoff,
                       p.statistic, statistic_is_above(p.statistic))
        obj, cells = res.objects, res.cells
        n = int(obj["is_mitolysosome"].sum()) if len(obj) else 0
        if len(cells):
            self.lbl_counts.setText(
                f"{n} mitolysosomes in {len(cells)} cell(s) — "
                f"{n / len(cells):.1f}/cell, "
                f"{cells['mitolyso_area_per_mito_area_pct'].mean():.2f}% of mito area"
            )
        else:
            self.lbl_counts.setText(f"{n} mitolysosomes, no cells segmented")

    # -- cutoff calibration --------------------------------------------------
    def _suggest_here(self):
        if self.result is None:
            QMessageBox.information(self, "Nothing yet", "Analyse an image first.")
            return
        c = suggest_cutoff(self.result.score_pixels(), self.result.params.statistic)
        if c is None:
            self.lbl_status.setText(
                "No separate quenched population in this image, so no cutoff "
                "can be read off it. Use a positive control, or calibrate "
                "over the whole folder."
            )
            return
        self.slider.setValue(int(round(c * 100)))
        self.lbl_status.setText(f"suggested cutoff {c:.2f} from this image")

    def _calibrate_folder(self):
        if not self.paths:
            QMessageBox.information(self, "No images", "Open a folder first.")
            return
        p = self.params()
        prog = QProgressDialog("Pooling the statistic…", "Cancel", 0, len(self.paths), self)
        prog.setWindowModality(Qt.WindowModal)
        pool = []
        for i, path in enumerate(self.paths):
            prog.setValue(i)
            prog.setLabelText(os.path.basename(path))
            if prog.wasCanceled():
                break
            try:
                pool.append(analyze(load_image(path), p).score_pixels())
            except Exception:  # noqa: BLE001
                continue
        prog.setValue(len(self.paths))
        c = suggest_cutoff_pooled(pool, p.statistic)
        if c is None:
            self.lbl_status.setText(
                "Pooled histogram shows no separate quenched mode. Either "
                "there is very little mitophagy in this folder, or the two "
                "populations are not separable at this signal level."
            )
            return
        self.slider.setValue(int(round(c * 100)))
        self.lbl_status.setText(
            f"pooled cutoff {c:.2f} from {len(pool)} images — "
            "keep this value fixed for every condition"
        )

    # -- outputs ---------------------------------------------------------------
    def _show_gallery(self):
        if self.result is None:
            QMessageBox.information(self, "Nothing yet", "Analyse an image first.")
            return
        res = self.result
        obj = res.objects
        if not len(obj):
            self.lbl_status.setText("no objects to show")
            return
        img = object_gallery(res.green, res.red, obj[obj["is_mitolysosome"]])
        name = "QC: called mitolysosomes"
        if name in self.viewer.layers:
            del self.viewer.layers[name]
        self.viewer.add_image(img, name=name, rgb=True)
        self.lbl_status.setText(
            "Rows are EGFP / mScarlet3 / merge, one column per object, both "
            "channels on a shared brightness scale. A real mitolysosome is a "
            "red object with a hole in the green row at the same place."
        )

    def _save_current(self):
        if self.result is None:
            QMessageBox.information(self, "Nothing yet", "Analyse an image first.")
            return
        d = QFileDialog.getExistingDirectory(self, "Save results into folder")
        if not d:
            return
        res = self.result
        stem = os.path.splitext(res.image_name)[0]
        res.objects.to_csv(os.path.join(d, f"{stem}_objects.csv"), index=False)
        res.cells.to_csv(os.path.join(d, f"{stem}_cells.csv"), index=False)
        res.params.to_json(os.path.join(d, f"{stem}_params.json"))
        _write_png(os.path.join(d, f"{stem}_overlay.png"),
                   overlay_image(res.green, res.red, res.objects, res.cell_labels,
                                 res.object_labels, res.pixel_size_um))
        if len(res.objects):
            _write_png(os.path.join(d, f"{stem}_gallery.png"),
                       object_gallery(res.green, res.red,
                                      res.objects[res.objects["is_mitolysosome"]],
                                      max_objects=24))
        self.lbl_status.setText(f"saved to {d}")

    def _run_batch(self):
        if not self.paths:
            QMessageBox.information(self, "No images", "Open a folder first.")
            return
        d = QFileDialog.getExistingDirectory(self, "Save batch results into folder")
        if not d:
            return
        p = self.params()
        prog = QProgressDialog("Analysing…", "Cancel", 0, len(self.paths), self)
        prog.setWindowModality(Qt.WindowModal)

        obj_all, cell_all, warns = [], [], []
        for i, path in enumerate(self.paths):
            prog.setValue(i)
            prog.setLabelText(os.path.basename(path))
            if prog.wasCanceled():
                break
            try:
                img = load_image(path)
                pi = Params(**dict(p.__dict__))
                if not pi.condition:
                    pi.condition = condition_from_name(os.path.basename(path))
                res = analyze(img, pi)
            except Exception as exc:  # noqa: BLE001
                warns.append(f"{os.path.basename(path)}: {exc}")
                continue
            obj_all.append(res.objects)
            cell_all.append(res.cells)
            warns += [f"{res.image_name}: {w}" for w in res.warnings]
            stem = os.path.splitext(res.image_name)[0]
            _write_png(
                os.path.join(d, stem + "_overlay.png"),
                overlay_image(res.green, res.red, res.objects, res.cell_labels,
                              res.object_labels, res.pixel_size_um),
            )
            hits = res.objects[res.objects["is_mitolysosome"]] if len(res.objects) else res.objects
            if len(hits):
                _write_png(os.path.join(d, stem + "_gallery.png"),
                           object_gallery(res.green, res.red, hits, max_objects=24))
        prog.setValue(len(self.paths))

        if obj_all:
            objects = pd.concat(obj_all, ignore_index=True)
            cells = pd.concat(cell_all, ignore_index=True)
            objects.to_csv(os.path.join(d, "all_objects.csv"), index=False)
            cells.to_csv(os.path.join(d, "all_cells.csv"), index=False)
            p.to_json(os.path.join(d, "params.json"))
            summarise_by_condition(cells).to_csv(
                os.path.join(d, "summary_by_condition.csv"), index=False)
        if warns:
            with open(os.path.join(d, "warnings.txt"), "w") as fh:
                fh.write("\n".join(warns))
        self.lbl_status.setText(
            f"batch done: {len(obj_all)} images → {d}"
            + (f"  ({len(warns)} warnings)" if warns else "")
        )


def _write_png(path: str, arr) -> None:
    try:
        from imageio.v3 import imwrite

        imwrite(path, arr)
    except Exception:
        try:
            from PIL import Image

            Image.fromarray(arr).save(path)
        except Exception:
            pass


def condition_from_name(name: str) -> str:
    """Use the non-numeric leading words of the filename as a condition.

    "LG H 6_59.lsm" -> "LG H". Crude, but it means a folder named by
    condition comes out of batch mode already grouped, and the column can
    be overwritten in the CSV afterwards.
    """
    stem = os.path.splitext(name)[0]
    parts = [t for t in stem.replace("_", " ").split() if t and not t[0].isdigit()]
    return " ".join(parts[:2]) if parts else ""


def summarise_by_condition(cells: pd.DataFrame) -> pd.DataFrame:
    """Per-image means first, then per-condition statistics over images.

    Averaging cells within an image before averaging images stops a single
    crowded field from dominating, and makes n the number of images rather
    than the number of cells. Cells sharing a coverslip and a field are not
    independent samples, and reporting n as cells overstates the evidence.
    For a publication, do the same thing one level up: mean per biological
    replicate, n = replicates.
    """
    if not len(cells) or "condition" not in cells.columns:
        return pd.DataFrame()
    metrics = [m for m in [
        "n_mitolysosomes", "mitolysosome_area_um2",
        "mitolyso_area_per_mito_area_pct", "mitolyso_per_100um2_cell",
        "mito_area_per_cell_area_pct",
    ] if m in cells.columns]
    per_image = cells.groupby(["condition", "image"], as_index=False)[metrics].mean()
    agg = per_image.groupby("condition")[metrics].agg(["mean", "std", "count"])
    agg.columns = ["_".join(c) for c in agg.columns]
    return agg.reset_index()
