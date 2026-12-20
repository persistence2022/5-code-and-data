# Editable model geometry

This folder contains the native CAD geometry used in manuscript Fig. 1 and the
graphical abstract. Edit the DWG files for geometric changes. The accompanying
PDF and SVG files preserve the projected linework as vectors.

## Sources and selection

`native/tower_model_for_figure.dwg` retains nine structural solids and the rotor
surface from the author-supplied whole-tower drawing. It includes the lattice,
transition, upper tube, nacelle and three-blade rotor. The unrelated reference
cylinder and construction objects are excluded.

`native/kk_joint_model_for_figure.dwg` retains the two-column/four-brace assembly,
eight gusset plates and the source bolt-line geometry: 14 solids and 190 lines.
Off-layer construction objects are excluded. Original coordinates and dimensions
are retained. `source_map.json` identifies the supplied filenames, selected
native entity handles, source checksums and viewing directions.

Both DWGs use millimetres (`INSUNITS=4`). The drawing UCS is set to World in the
delivered copies. Projection cameras use WCS view vectors (-1,-1,0.12) for the
tower and (1,1,0.25) for the KK joint. The drawings show the undeformed geometry. The stress responses and the 168.3 m moment arm come from the static calculation described in Section 2.

## Files

- `native/`: selected editable geometry, saved in AutoCAD 2018 DWG format.
- `projections/`: native AutoCAD vector PDFs and corresponding navy SVGs.
- `geometry/`: compact JSON preserving every projected path, suitable for
  MATLAB and native PowerPoint freeform generation. Coordinates are PDF points
  on a cropped canvas with a top-left origin; they are not physical millimetres.
- `scripts/`: actual AutoLISP plotting commands, a portable isolated AutoCAD
  launcher, and a PDF-to-vector conversion program.

The hidden-line PDFs already express the projected curves as native M/L
segments. Their 54,293 tower paths and 4,430 joint paths are preserved without
simplification. The converter supports analytic cubic Bezier commands when they
occur and never replaces them with sampled points. The SVGs contain no bitmap
or external dependency. Recoloring changes only strokes to navy (#19354C).

## Rebuild the projections

Actual authoring used AutoCAD Core Engine Console 2026 (W.60.0.0,
R25.1.60.0.0), its DWG To PDF driver, Legacy Hidden mode, DISPSILH=1,
ISOLINES=0 and FACETRES=2. Python 3.12.14 with pypdf and lxml converted the
native PDF operators to SVG and compact JSON. AutoCAD requires a separate licence.

Use a new independent build directory:

```powershell
python scripts/export_models.py --accoreconsole (Get-Command accoreconsole.exe).Source --output-dir "../../../model_projection"
python scripts/convert_pdf_to_geometry.py --projection-dir "../../../model_projection" --output-dir "../../../model_vector"
```

The plot scripts retain the selected entity handles and use the ISO full-bleed
A3 medium from the installed DWG To PDF driver. If a different AutoCAD release
uses another localized media name, change only that media string, re-export,
and check the resulting view. The delivered SVG and JSON can be regenerated
directly from `projections/` without AutoCAD:

```powershell
python scripts/convert_pdf_to_geometry.py --projection-dir projections --output-dir "../../../model_vector"
```

The launcher copies DWGs before opening them. Temporary profiles, logs and
scratch files are confined to the build directory. It never saves over a
delivered native source. The AutoLISP commands were actually executed for the
delivered PDF exports; the Python launcher packages those same commands for
portable execution. The two AutoLISP files retain their executed CP936 encoding
for the localized A3 media name; open them using that encoding if editing the
media string. A software or camera change requires visual rechecking.
