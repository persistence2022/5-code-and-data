# Figure 1. From grouped rainflow cycles to a fatigue ranking

The [PowerPoint source](../Figure_1_Methodology.pptx) retains native text, curves, arrows, interval marks and 13 Office Math expressions. The tower and space KK joint use separate display scales. Their AutoCAD projections comprise 54,293 and 4,430 paths in 425 and 35 freeforms. See the [geometry documentation](../../model_geometry/README.md).

## Reading the panels

- **(a)** The 342 histories supply 181,009 weighted rows, including half cycles. The arrow at the hub denotes increasing force in the tabulated coordinate. The section mark identifies the corresponding positive moment. The signed mapping uses a lever arm of 168.3 m, so +600 kN corresponds to +100,980 kN m. The plot shows two oriented TC1-18 responses at nominal and half preload. The three drawn cycles illustrate ordered endpoint pairs.
- **(b)** The two states share labelled supports and masses. Only response-informed grouping uses the dashed branch. Each contrast uses the same endpoints and the same range-based fatigue law.
- **(c)** Splitting at response knots and fatigue knees permits an edge search. The illustrated decision intervals show the three sign outcomes relative to zero.
- **(d)** Full-record calculations compare three weight assignments. Independent checks include selected Bernstein enclosures and rainflow recounts on 4,104 stress histories. The bars give the signed TC1-18 contributions for half versus nominal preload. For TC2-18, the shaded triangle lies inside the ranking-loss region for 128 informed cells and uniform marginal scale factors between 0.999 and 1.001. The orange rank shift maximizes the probability for the inner staircase. The diagonal gives a common scale. The last chart bounds the smallest nodal error permitting a full-record tie at unit scales and primary weights. The endpoints are a sufficient lower bound and a feasible upper bound, rounded outwards. They do not estimate finite-element error.

The [input records](scientific_data.json) identify the data tables and the [workflow table](../../../figures/data/Fig01_workflow_nodes.csv) lists the steps. The chart of nodal errors uses a common linear scale for both welds, with values in MPa. The PowerPoint drawing script reads the unrounded endpoints from the input records and labels them to five decimal places.

## Reproduction

Use PowerShell in this directory on Windows with Microsoft PowerPoint, Times New Roman, Cambria Math, Python, lxml and PyMuPDF. Choose new output directories. The first command restores the projected paths and checks the numerical sources. The second uses PowerPoint to redraw the nodal chart with editable text boxes and lines, group the objects, and save the drawing and its PDF, EMF and PNG exports. The last command produces an SVG with outlined text.

~~~powershell
python -B native_methodology.py --output ..\reconstruction\Figure_1_Methodology.pptx
.\export_powerpoint.ps1 -InputPptx ..\reconstruction\Figure_1_Methodology.pptx -OutputDirectory ..\reconstruction\export -DrawNodalBounds
python -B ..\..\..\code\outline_publication_svg.py --input ..\reconstruction\export\Figure_1_Methodology.pdf --output ..\reconstruction\svg
~~~

The layout template includes the completed nodal chart. Omit `-DrawNodalBounds` to export that template directly. PowerPoint opens the specified file read-only and saves the exports in the new directory. The script closes its own work copies and leaves other presentations open. The other plotted marks are native objects in the layout and should be updated alongside their supporting data if the analysis changes.
