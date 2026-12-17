# Point dose in the classroom model

For a point inside the head, each active beam contributes rate × minutes × DAF(depth) × RDF(radius). Rate is in Gy/min and both lookup factors are dimensionless, so the result is in Gy. Blocked beams are excluded before projection. Points outside the ellipsoid receive zero in this tissue-only model. The geometric screening radius of 15 mm does not truncate the radial response, which extends to 22.5 mm. The combined function sums in batches to limit memory while preserving the input grid shape.

## Hand checks for a one-minute interval

Use a synthetic focus at the head origin. A beam entering at (80,0,0) along negative X has depth 80 mm there. DAF = 1.1 − 80/200 = 0.7 and RDF = 1. At (0,15,0) depth is unchanged and RDF = 0.5, giving 0.35 times the reference rate for one minute. A second beam entering at (0,100,0) along negative Y contributes a factor 1.1 − 100/200 = 0.6 at the origin. The sum factor is 1.3. Blocking either source leaves only the other term.

## Assigned geometry

Run python point_demo.py to regenerate the one-minute examples and point_contributions.csv. At the assigned focus all radii are zero and the active depths are between 20 and 200 mm. A separate check uses the sum of Euclidean entry-to-focus lengths L in millimetres. The one-minute total is the reference rate times (1.1 N − L/200) for N active beams. Tests also compare four points against scalar formulas using cross products from the sources. These samples cannot establish whole-volume coverage, OAR maximum or fall-off. The interval is a normalization choice for software verification only.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
