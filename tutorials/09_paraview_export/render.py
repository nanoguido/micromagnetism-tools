"""Renders amplitude and phase of exported mode maps with ParaView (run with pvpython).

    pvpython render.py VTK_DIR [OUT_DIR] [--component z]

For every mode_f*.vti / mode_f*.vtu in VTK_DIR it writes <name>_amp.png and
<name>_phase_<component>.png: a slice through the middle of the film (or the whole
surface for .vtu), coloured by the amplitude and by the phase with a cyclic map.
"""
import glob
import os
import sys

from paraview.simple import (OpenDataFile, Slice, Threshold, Show, Hide, ColorBy, GetActiveViewOrCreate,
                             GetColorTransferFunction, GetScalarBar, ResetCamera, SaveScreenshot,
                             GetDisplayProperties, Render)

args = [a for a in sys.argv[1:] if not a.startswith("--")]
comp = "z"
if "--component" in sys.argv:
    comp = sys.argv[sys.argv.index("--component") + 1]
src_dir = args[0]
out_dir = args[1] if len(args) > 1 else src_dir
os.makedirs(out_dir, exist_ok=True)

view = GetActiveViewOrCreate("RenderView")
view.ViewSize = [900, 800]
view.OrientationAxesVisibility = 0
view.Background = [1, 1, 1]
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass

files = sorted(glob.glob(os.path.join(src_dir, "mode_f*.vti")) + glob.glob(os.path.join(src_dir, "mode_f*.vtu")))
for fn in files:
    name = os.path.splitext(os.path.basename(fn))[0]
    r = OpenDataFile(fn)
    mag = Threshold(Input=r, Scalars=["CELLS", "mask"])
    try:
        mag.LowerThreshold, mag.UpperThreshold = 0.5, 1.5
    except AttributeError:
        mag.ThresholdRange = [0.5, 1.5]
    if fn.endswith(".vti"):  # flat film: slice through the middle of the thickness
        b = r.GetDataInformation().GetBounds()
        obj = Slice(Input=mag)
        obj.SliceType.Origin = [0, 0, 0.5 * (b[4] + b[5])]
        obj.SliceType.Normal = [0, 0, 1]
    else:
        obj = mag
    d = Show(obj, view)
    for field, cmap, rng, title in (("amp", "Inferno (matplotlib)", (0, 1), "amplitude"),
                                    (f"phase_{comp}", "hsv", (-180, 180), f"phase of m_{comp} (deg)")):
        ColorBy(d, ("CELLS", field))
        lut = GetColorTransferFunction(field)
        lut.ApplyPreset(cmap, True)  # hsv is cyclic: -180 and +180 get the same colour
        lut.RescaleTransferFunction(*rng)
        try:
            lut.NanColor = [0.85, 0.85, 0.85]
        except AttributeError:
            pass
        bar = GetScalarBar(lut, view)
        bar.Title = title
        bar.ComponentTitle = ""
        bar.TitleColor = bar.LabelColor = [0, 0, 0]
        bar.TitleFontSize, bar.LabelFontSize = 22, 18
        bar.ScalarBarLength = 0.6
        bar.ScalarBarThickness = 20
        bar.RangeLabelFormat = "%.0f" if field != "amp" else "%.1f"
        bar.Visibility = 1
        view.CameraPosition = [0, 0, 400]
        view.CameraFocalPoint = [0, 0, 0]
        view.CameraViewUp = [0, 1, 0]
        ResetCamera()
        Render()
        tag = "amp" if field == "amp" else f"phase_{comp}"
        SaveScreenshot(os.path.join(out_dir, f"{name}_{tag}.png"), view, ImageResolution=[900, 800])
        bar.Visibility = 0
    Hide(obj, view)
print(f"{len(files)} modes rendered into {out_dir}")
