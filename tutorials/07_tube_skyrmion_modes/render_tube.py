"""Renders the exported tube modes with ParaView (run with pvpython).

    pvpython render_tube.py VTK_DIR [OUT_DIR]

For every mode_f*.vtu in VTK_DIR (written by `python -m mmfmr vtk ... --vtu`) it writes <name>_amp_n.png and
<name>_phase_n.png: the shell around the skyrmion seen from outside (camera on the +x axis, z up), coloured by the
amplitude and by the phase of the normal component δm_n (cyclic map, -180..180 degrees), and a composite
modes_paraview.png with all of them.
"""
import glob
import os
import sys

from paraview.simple import (OpenDataFile, Show, Hide, ColorBy, GetActiveViewOrCreate, GetColorTransferFunction,
                             GetScalarBar, SaveScreenshot, Render, Text)

src_dir = sys.argv[1]
out_dir = sys.argv[2] if len(sys.argv) > 2 else src_dir
os.makedirs(out_dir, exist_ok=True)

view = GetActiveViewOrCreate("RenderView")
view.ViewSize = [700, 700]
view.OrientationAxesVisibility = 1
view.Background = [1, 1, 1]
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass

shots = []
for fn in sorted(glob.glob(os.path.join(src_dir, "mode_f*.vtu"))):
    name = os.path.splitext(os.path.basename(fn))[0]
    f_ghz = name.replace("mode_f", "").replace("GHz", "")
    r = OpenDataFile(fn)
    d = Show(r, view)
    Render(view)                                    # first render (it resets the camera), then place the camera
    r.UpdatePipeline()
    amax = r.CellData["amp_n"].GetRange()[1]
    for arr, cmap, rng, title in (("amp_n", "Inferno (matplotlib)", (0, amax), "amplitude of dm_n"),
                                  ("phase_n", "hsv", (-180, 180), "phase of dm_n (deg)")):
        ColorBy(d, ("CELLS", arr))
        lut = GetColorTransferFunction(arr)
        lut.ApplyPreset(cmap, True)
        lut.RescaleTransferFunction(*rng)
        lut.NanColor = [0.8, 0.8, 0.8]
        bar = GetScalarBar(lut, view)
        bar.Title = title
        bar.ComponentTitle = ""
        bar.TitleColor = bar.LabelColor = [0.5, 0.5, 0.5]
        d.SetScalarBarVisibility(view, True)
        txt = Text(Text=f"f = {float(f_ghz):.2f} GHz")
        td = Show(txt, view)
        td.Color = [0.5, 0.5, 0.5]
        td.FontSize = 14
        td.WindowLocation = "Upper Left Corner"
        view.CameraPosition = [600, 0, 0]          # (nm) outside the tube, on the skyrmion (phi = 0)
        view.CameraFocalPoint = [95, 0, 0]
        view.CameraViewUp = [0, 0, 1]
        view.CameraParallelProjection = 1
        view.CameraParallelScale = 45
        Render(view)
        out = os.path.join(out_dir, f"{name}_{arr}.png")
        SaveScreenshot(out, view, ImageResolution=[700, 700])
        shots.append(out)
        print("wrote", out)
        d.SetScalarBarVisibility(view, False)
        Hide(txt, view)
    Hide(r, view)

try:  # composite with matplotlib, if pvpython has it
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.image as mpimg
    names = sorted({os.path.basename(s)[:-len("_amp_n.png")] for s in shots if s.endswith("_amp_n.png")})
    fig, axs = plt.subplots(2, len(names), figsize=(3.2 * len(names), 6.4), squeeze=False)
    for j, nm in enumerate(names):
        for i, arr in enumerate(("amp_n", "phase_n")):
            axs[i, j].imshow(mpimg.imread(os.path.join(out_dir, f"{nm}_{arr}.png")))
            axs[i, j].axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "modes_paraview.png"), dpi=150)
    print("wrote", os.path.join(out_dir, "modes_paraview.png"))
except ImportError:
    pass
