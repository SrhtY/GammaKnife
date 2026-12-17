# Sampling and convergence

Run `python sampling.py` for results/convergence.csv. All values use the initial 122 active beams and a one-minute interval. Timing covers grid construction, dose evaluation and summaries on this machine, excluding the shared setup. Times vary by machine.

The target and OAR are spheres of radius 15 mm. The fall-off criterion is 20 mm beyond the target surface, so its radius is 35 mm. The union of the shell's bounding box and the OAR fits in x = [−65,15], y = [25,95], z = [−35,35] mm. Round bounds outward from the isocenter to the lattice and keep tissue nodes in the head. This covers the relevant neighborhood, not the entire head. The optional restricted mode retains just the two spherical volumes plus boundary samples for faster iteration.

For each sphere, project a nested cube-face mesh radially onto the exact spherical surface. Use 2n intervals per edge where n is the next power of two at least radius/spacing. This gives 24n²+2 unique samples before clipping. Exclude the portion of the 35 mm sphere outside the scalp. Combine interior and surface extrema. Compute volume means from Cartesian nodes only, avoiding surface oversampling.

For q = point minus focus and unit direction u, depth equals the entry-to-focus distance plus q·u. Squared radius equals |q|² − (q·u)², clipped at zero for roundoff. Reuse beam geometry and lookup tables in blocks of 4096 points. At 122 beams each float64 block matrix is about 3.8 MiB. Snap absolute depths below 10⁻¹⁰ mm to zero in both dose implementations because a tiny negative error would otherwise drop the 0.5 surface factor. The projection method is checked against the general point calculation at 1,136 points including every skin entry.

Use 4 mm for debugging, 2 mm for preliminary comparisons, 1 mm for routine analysis and 0.5 mm for final checks. Relative changes between successive resolutions are empirical evidence only. Sampled extrema do not certify continuous bounds. Repeat the checks after changing the beam mask or focus.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
