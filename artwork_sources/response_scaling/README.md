# Figure S9. Half and nominal preload under response scaling

The [PowerPoint drawing](../../figures/native/FigS09_response_scale_domains.pptx) has four groups. Panels (a) and (b) show TC1-18 and TC2-18. Panels (c) and (d) enlarge their boxed corners. Teal indicates higher damage under half preload, orange higher damage under nominal preload. Solid lines mark equal damage. The dashed diagonal applies a common factor. The dot denotes unit factors. Each panel has its own key.

## Calculate the boundaries

From the Data and Code root, run MATLAB with a new output filename.

```matlab
addpath(fullfile(pwd,'code'))
scale_zero_contours(fullfile(pwd,'scale_coordinates.csv'));
```

The calculation evaluates weighted cubic and fifth-power branches with their own knee crossings. It inverts both damage curves on their common damage interval by bisection. Refinement continues until the absolute residual at every vertex and segment midpoint is below 1e-10 times unscaled nominal damage. The [coordinate file](../../figures/data/FigS09_zero_contours.csv) contains nine vertices per weld. Each detail panel uses the same nine coordinates as the corresponding full domain. The independent sums in `python -B scripts/verify_graphic_inputs.py` use all original weighted rows.

## Rebuild the drawing

Use Windows with Microsoft PowerPoint running and the Python packages in [requirements.txt](requirements.txt). From the Data and Code root, choose a new output directory.

```powershell
python -B artwork_sources/response_scaling/draw_scale_domains.py --output scale_drawing
```

The script copies the page setup and theme from the delivered PPTX, removing the drawing layer from the copy. It uses the coordinate CSV and PowerPoint's native drawing commands to reconstruct the four panels, paths, keys, markers and labels. It binds the new document by its absolute path, saves it and reopens that file read-only to export PDF, EMF and PNG. The drawing script calls PowerPoint through pywin32. The [SVG converter](../../code/outline_publication_svg.py) uses lxml and PyMuPDF to turn the exported PDF into vector paths. The JSON file records SHA-256 digests for the editable presentation and its PDF, EMF and SVG exports. Office files may differ in internal identifiers between runs.

The source manifest covers the three source files in this folder. The delivered presentation and vector exports have a separate digest file in [figures/publication](../../figures/publication/FigS09_response_scale_domains.json).
