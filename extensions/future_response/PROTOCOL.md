# Response update design

The archive builders use the original six training responses before the twenty prescribed response pairs are constructed. Each hotspot has eight shape changes and two exact controls. Shape changes use transition-coordinate shifts of -0.10, -0.05, 0.05 and 0.10; local slopes are multiplied by 0.8 or 1.2 over normalized coordinates [0.43, 0.57]; two combined changes are included. Identity and constant-offset responses are controls. Every response pair is evaluated at thresholds -0.5%, 0% and 0.5%.

The fixed K2 rule retains its original nodes and weights. Rebuilding uses the original weighted endpoint rows and the prescribed finite response collection. Geometry and response-informed archives retain 128, 512 or 2048 cells. The normalized numerical tolerance is 1e-10. Seven rotated timing repetitions follow a warmup, with rebuild preparation and query time reported separately.

These deterministic response changes test response-transfer and archive information under the retained loading measure. The response-change design was developed after the original preload analyses. Mathematical and numerical conditions are given in Supplementary Information, Section S8.1. Execution commands and output dependencies are given in the package `REPRODUCTION_GUIDE.md`.
