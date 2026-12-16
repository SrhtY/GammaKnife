# Selecting the model beam width

The primary score is the mean target dose above 40 Gy. The minimum target dose must reach 40 Gy, the OAR peak must stay at or below 16 Gy and the peak on the 35 mm shell inside the head must stay at or below 20 Gy. Each ranked mask receives the shortest simulated interval meeting the sampled minimum. An exact tie in the final comparison favors lower OAR maximum. This operationalizes the instruction to avoid excess target dose. Prioritizing the OAR beyond its ceiling can change the choice.

## Model and search

The assignment gives a 2 mm adjustment step and one radial profile. Interpret the diameter D as full width at half maximum. Scale both shoulders proportionally and hold the axial response and central output fixed. The radial factor equals 1 through D/4, decreases linearly to zero at 3D/4, and stays zero. Recompute cylinder overlap using D/2, block every positive intersection, and progressively reopen beams in increasing volume order. Equal volumes preserve source order. All positions, the 201 directions and the single focus are shared across widths.

The course model has no specified diameter range. Use every positive even size through 140 mm. At this width even the flat core reaches the entire 35 mm evaluation shell. Larger widths cannot improve coverage relative to that shell under this model. In particular the shell point 35 mm superior to the focus lies inside the head. For each source its axial depth there is at least 27.006 − 35 sin(36°) > 6 mm. Along this displacement the depth decreases, so the depth factor either increases on the attenuation branch or stays above 0.65 in buildup. With the flat radial core this gives more than half of the focus dose for every beam, violating the shell limit if the focus reaches 40 Gy. These mathematical widths are not an equipment list.

- screen.csv contains 11,260 width and mask rows at 2 mm resolution. Rows with no coverage have undefined time and dose metrics, recorded as nan. They fail the screen.
- fine.csv retests 370 configurations across five qualifying widths at 0.5 mm. Grids and surface meshes are nested. An existing violation cannot be repaired by adding samples because the minimum covering time can only increase and previously sampled maxima remain in the set.
- refinement.csv records tighter boundary searches. Within a width, start with the lowest eligible mesh mean. Adding boundary samples can only maintain or increase the exposure. The volume grid for the mean stays fixed. Skip later masks once their lower bound exceeds the best verified mean.
- by_diameter.csv gives one refined row per feasible diameter. sensitivity.csv checks the two closest 32 mm candidates on a 0.25 mm target grid. This is a target-only sensitivity test.
- selected.json, mask.csv, field.npz, metrics.json, slices.png and the DVH outputs describe the final 32 mm course simulation. The earlier 30 mm baseline is separate.

The selected profile has a flat radius of 8 mm, a 16 mm half-maximum radius and a 24 mm cutoff. Of 201 axes, 113 start active and 27 are reopened. Compared with the 30 mm reference, the mean falls from 64.56 to 59.45 Gy and the OAR peak rises from 8.41 to 15.37 Gy. The 32 mm masks with 139 and 140 beams are effectively tied at this model's precision. Only the ranked mask family was tested. The results neither prove a continuous global optimum nor validate a clinical plan.

Author: Serhat Yaylacam
