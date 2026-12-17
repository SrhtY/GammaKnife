# Initial dose distribution

Run python dose_analysis.py followed by python dose_figures.py. The baseline folder holds the mask, metrics, DVH data and figures. In field.npz, rate[i,j,k] is Gy/min at (x[i], y[j], z[k]) mm. NaN denotes positions outside tissue. Multiply by the minutes value in metrics.json for the plotted field. The slices use increasing MRI coordinates. Gray denotes exterior space.

For the initial 118 active beams, use the shortest simulated interval that gives 40 Gy at the sampled PTV minimum. This interval is 40 / 0.37625171001944646 = 106.3118092 minutes. Calculations retain full precision. This is a model normalization for the course exercise only.

At 0.5 mm spacing the field contains 2,739,216 tissue nodes. The PTV and OAR each have 113,081 equal-weight volume samples. At each threshold the cumulative histogram counts samples at or above that dose. Boundary samples are excluded from volume statistics. For extrema, compare the grid to the exact-radius surface samples, then refine the best 32 surface candidates with nine rounds of progressively smaller projected offsets. The fall-off test includes only the in-head portion of the 35 mm sphere. The Stage 6 point calculation reproduces the three reported extrema within 10⁻¹² Gy.

Every sampled target point reaches 40 Gy. The target mean is 64.50 Gy, D95 is 49.38 Gy and the grid maximum is 77.56 Gy. The spread reflects the concentration near the common focus. With this mask, lowering time to reduce the central dose also lowers the minimum below prescription. The sampled OAR maximum is 8.55 Gy despite zero dose at its center. Its most exposed region lies on the side facing the target. The shell maximum is 19.12 Gy, leaving only 0.88 Gy below the 20 Gy bound. This initial plan already meets every limit. These are sampled values under the assumed source geometry and simplified profiles. They cannot establish continuous bounds or clinical suitability.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
