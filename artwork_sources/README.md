# Editable figures

| Diagram | Native drawing | Data and commands |
|---|---|---|
| Fig. 1 | [Methodology](figure_1/Figure_1_Methodology.pptx) | [Geometry, fields and export](figure_1/source/README.md) |
| Fig. S9 | [Scale domains](../figures/native/FigS09_response_scale_domains.pptx) | [Domain calculation and PowerPoint drawing](response_scaling/README.md) |
| Graphical abstract | [Research overview](graphical_abstract/graphical_abstract.pptx) | [Geometry, fields and export](graphical_abstract/source/README.md) |

The native PPTX drawings contain editable groups, text, paths and connectors. The two structural diagrams include native Office Math. The [CAD sources](model_geometry/README.md) give the projection conventions. The [evidence map](SCIENTIFIC_SOURCES.md) identifies the plotted quantities and the role of each schematic. The [panel index](../figures/figure_data_index.csv) also covers all MATLAB plots.

## Dependencies and working directories

The quantitative entry uses MATLAB R2024b for Windows and the supplied arrays. The drawing and export steps use Microsoft PowerPoint 16.0, Times New Roman and Cambria Math. Rebuilding CAD projections from the supplied DWG files requires AutoCAD. Converting the projected PDFs to vector paths uses Python 3.12, pypdf and lxml. Use the [CAD requirements](model_geometry/requirements.txt) in a separate environment because the lxml version differs from the one used for the PowerPoint drawings. All three drawings are editable in PowerPoint. PowerPoint exports each drawing directly to PDF and EMF. For Fig. S9, Python uses pywin32 to draw the scale domains in PowerPoint and lxml and PyMuPDF to convert the exported PDF to an outlined SVG.

For the 20 quantitative PDFs, the optional font-embedding script uses Adobe Illustrator 30.0. For Word, the SVG conversion uses Python with lxml and the `pymupdf` module providing `Page.get_svg_image`. The export environment reported PyMuPDF 2.2 with MuPDF 1.28.6. For Fig. 1 and the graphical abstract, install lxml from the [Fig. 1 requirements](figure_1/source/requirements.txt) or the [abstract requirements](graphical_abstract/source/requirements.txt). The SVG step additionally uses PyMuPDF. The [Fig. S9 requirements](response_scaling/requirements.txt) include the drawing and conversion dependencies. The supplied SVGs contain vector glyph outlines. For Fig. S9 the zero-length round dash pattern is expressed as circles along the four dotted axes to keep it visible in Word.

Use a separate copy for editing and new output directories. [Publication figures](../README.md#publication-figures) gives the commands for MATLAB, PowerShell and Python. A changed PowerPoint drawing requires fresh vector exports and a corresponding native/PDF/EMF/SVG digest set in its JSON file before running the combined export. This check binds the PowerPoint drawing to its published artwork.
