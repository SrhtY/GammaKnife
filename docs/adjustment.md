# Time and mask comparison

Course simulation only. Run python dose_analysis.py first and then python adjustment.py. The baseline folder contains the original 30 mm field. The adjustment folder contains the reference mask, timing checks, ranked comparisons and refined checks. No device settings have been validated.

## Time first

The deliberately simple starting estimate sets the focus to 40 Gy. This leaves the least exposed sampled target point at 21.05 Gy. Since the model scales linearly with time, divide the prescription by the smallest target rate instead. The result, 102.9647053 simulated minutes, meets the sampled target minimum exactly. With the initial mask the fall-off ceiling binds first at 104.623561 minutes. Increasing time beyond the coverage minimum adds dose without improving the fraction covered.

## Compare masks

Keep the initial 122 active beams and add the other 79 one by one in ascending order of overlap. Use cumulative sums of individual one-minute contributions for all 80 masks. For each mask independently recompute time from its sampled minimum. Evaluate both volumes and three surfaces at 0.5 mm, excluding the exterior portion of the shell. Volume means use Cartesian nodes alone. The comparison chart and sweep.csv use the common mesh. Of these 80 cases, 48 pass the sampled limits. This comparison covers ordered additions only.

For the baseline, the passing candidate with lowest sampled target mean and the masks either side of the OAR cutoff, refine the surface extrema locally as in Stage 8 and rescale. Use refined.csv for comparisons. At 46 additions the target mean drops by 1.65 Gy and the fall-off maximum drops by 4.84 Gy, while the OAR maximum rises by 7.08 Gy. The 47th addition still passes but raises the mean slightly. The 48th brings the OAR maximum to 16.0062 Gy, above the ceiling. Numerical precision and model uncertainty limit interpretation close to the cutoff.

## Final plan

Irradiation time and blocking, the first two measures in the assignment's priority order, already meet every limit at the nominal 30 mm width. The final plan therefore reopens 46 beams (168 active) with one segment, one isocenter and the nominal collimator. It is saved in results/diameters/selected.json and matches candidate_46. The initial blocked mask remains available in fixed_width.json. The [diameter search](diameter.md) records what a costlier collimator change would add, and why it is not adopted.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
