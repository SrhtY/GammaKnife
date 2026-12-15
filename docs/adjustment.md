# Time and mask comparison

Course simulation only. Run python dose_analysis.py first and then python adjustment.py. The baseline folder contains the selected field. The adjustment folder contains the selection, timing checks, ranked comparisons, refined checks and an alternative field. No device settings have been validated.

## Time first

The deliberately simple starting estimate sets the focus to 40 Gy. This leaves the least exposed sampled target point at 21.05 Gy. Since the model scales linearly with time, divide the prescription by the smallest target rate instead. The result, 102.9647053 simulated minutes, meets the sampled target minimum exactly. With the initial mask the fall-off ceiling binds first at 104.623561 minutes. Increasing time beyond the coverage minimum adds dose without improving the fraction covered.

## Compare masks

Keep the initial 122 active beams and add the other 79 one by one in ascending order of overlap. Use cumulative sums of individual one-minute contributions for all 80 masks. For each mask independently recompute time from its sampled minimum. Evaluate both volumes and three surfaces at 0.5 mm, excluding the exterior portion of the shell. Volume means use Cartesian nodes alone. The comparison chart and sweep.csv use the common mesh. Of these 80 cases, 48 pass the sampled limits. This comparison covers ordered additions only.

For the baseline, the passing candidate with lowest sampled target mean and the masks either side of the OAR cutoff, refine the surface extrema locally as in Stage 8 and rescale. Use refined.csv for comparisons. At 46 additions the target mean drops by 1.65 Gy and the fall-off maximum drops by 4.84 Gy, while the OAR maximum rises by 7.08 Gy. The 48th addition brings the OAR maximum to 16.0062 Gy, above the ceiling even though the excess is small. Numerical precision and model uncertainty limit interpretation close to the cutoff.

## Selection

Prioritize the assignment's instruction to keep intersecting beams blocked if time alone achieves coverage and the two ceilings. Retain the initial mask with a single segment and center. The half-maximum diameter remains 30 mm and the radial support extends to 22.5 mm. Full precision, beam IDs, focus and parameters appear in selected.json. Multiple segments, changes in focus and different diameters are unnecessary to satisfy the sampled objectives. The baseline retains a high target mean and a narrow 0.317 Gy fall-off margin. This is a priority-based choice, not proof of optimality or continuous compliance. Results depend on the assumed source layout and geometric radius.
