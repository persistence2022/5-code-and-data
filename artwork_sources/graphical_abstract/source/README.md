# Graphical abstract

*When do grouped rainflow cycles preserve fatigue damage rankings under uncertain stress calibration?*

The [native slide](../graphical_abstract.pptx) contains the projected tower and joint, the boundary diagram, decision counts, signed interval contributions and the dependence comparison. Text and paths remain editable. The slide uses three native Office Math objects. The [input records](scientific_data.json) link the two response curves, the contribution arrays and the threshold counts to the numerical results.

The bottom panel compares independent and maximally adverse couplings for 128 and 2048 response-informed cells and the full record. The markers show interval midpoints on a logarithmic probability axis in percent. The labels give rounded midpoints. The more precise full-record estimates in Table 5 use a finer grid on the active interval. The input is the half versus nominal TC2-18 comparison with uniform marginal factors between 0.999 and 1.001. [Probability table](../../../results/order_probability/order_probability.csv) gives the numerical brackets.

## Reconstruct the geometry

Run the following from this directory with Python and lxml. The script checks the title, supplied data digests and math objects, places the native legends and constructs the tower and joint freeforms from `geometry`. The other content comes from the editable PowerPoint layout. The source includes 54,293 paths for the tower and 4,430 for the joint. See [model geometry](../../model_geometry/README.md) for view selection and units.

```powershell
python -B rebuild_graphical_abstract.py --output ..\reconstruction\graphical_abstract.pptx
.\export_powerpoint.ps1 -InputPptx ..\reconstruction\graphical_abstract.pptx -OutputDirectory ..\reconstruction\export
```

The editable slide is the master for the title, annotations and plotted marks. Keep the two title lines, PowerPoint document title and the title in the scientific inputs consistent. The export script opens a read-only copy and retains the editable master.

To convert the PDF into an outlined SVG, run the following command from this directory with PyMuPDF and lxml.

~~~powershell
python -B ..\..\..\code\outline_publication_svg.py --input ..\reconstruction\export\graphical_abstract.pdf --output ..\reconstruction\svg
~~~

Use fresh paths. The export script requires Microsoft PowerPoint for Windows. It generates the vector PDF, EMF and a PNG preview. For changes to the response or threshold results, update the corresponding PowerPoint data marks, text and scientific inputs together.
