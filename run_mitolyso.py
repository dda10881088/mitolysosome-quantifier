#!/usr/bin/env python3
"""Launch the mitolysosome quantifier in napari.

    python run_mitolyso.py                 # empty viewer
    python run_mitolyso.py path/to/folder  # or a single file
"""

import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def main() -> int:
    try:
        import napari
    except ImportError:
        print(
            "napari is not installed.\n"
            "  pip install -r requirements.txt\n",
            file=sys.stderr,
        )
        return 1

    from mitolyso.gui import MitoLysoWidget
    from mitolyso.imageio import list_images

    viewer = napari.Viewer(title="Mitolysosome quantifier")
    widget = MitoLysoWidget(viewer)
    viewer.window.add_dock_widget(widget, area="right", name="Mitolysosomes")

    if len(sys.argv) > 1:
        target = sys.argv[1]
        if os.path.isdir(target):
            paths = list_images(target)
            if paths:
                widget._set_paths(paths)
        elif os.path.isfile(target):
            widget._set_paths([target])

    napari.run()
    return 0


def _alert(message: str) -> None:
    """The Mac app has no console, so show start-up failures in a dialog."""
    import subprocess

    subprocess.run([
        "osascript", "-e", "on run argv", "-e",
        'display alert "Mitolysosome Quantifier could not start" message (item 1 of argv)',
        "-e", "end run", message,
    ])


if __name__ == "__main__":
    try:
        code = main()
    except Exception as exc:  # noqa: BLE001
        if os.environ.get("MITOLYSO_APP"):
            _alert(f"{exc}\n\nDetails: ~/Library/Logs/MitolysosomeQuantifier.log")
        raise
    raise SystemExit(code)
