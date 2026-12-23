# Geometric screening in the course model

The OAR has center C = (0,50,20) mm and radius R = 15 mm. It lies inside the head because even the upper bound (15/80)² + (65/100)² + (35/80)² is below one. The cylinder extends through the head on both sides of the focus. The complete sphere is downstream of every source, so clipping the cylinder at the source or skin does not alter this overlap.

For a source S and normalized inward direction u, calculate the displacement v = C−S from the source to the OAR center. Its axial projection is (v·u)u. Subtracting this projection gives the perpendicular displacement v⊥ = v−(v·u)u. The shortest distance between the beam axis and OAR center is therefore d = ‖v⊥‖.

To calculate the cylinder-sphere intersection volume, take z along the beam axis measured from the plane through C. Each spherical cross-section has radius a = √(R²−z²). Its intersection with the beam disk of radius r gives the cross-sectional overlap area.

The intersection area is zero when d ≥ a+r, and π min(a,r)² when d ≤ |a−r|. For partial overlap, define the sector half-angles:

- α = arccos((d²+a²−r²)/(2da))
- β = arccos((d²+r²−a²)/(2dr))

The intersection area is the sum of the two circular sectors minus the combined triangular area:

A(z) = a²α + r²β − ½√q

where q = (−d+a+r)(d+a−r)(d−a+r)(d+a+r).

By symmetry, the total intersection volume is twice the integral of A(z) over the positive half of the sphere. Integration is restricted to z ≤ z_max, where z_max = √(R²−max(0,d−r)²), because slices beyond this limit cannot intersect the beam. Adaptive numerical quadrature splits the integration interval at transitions between intersection regimes. The independent check integrates annular shells instead.

A coaxial beam with r=R covers the whole sphere, 4500π mm³. For r=9 and R=15 subtract the uncovered 12 mm effective-radius term to obtain 4π(15³−12³)/3 = 2196π mm³. At d=30 mm with r=R=15 the surfaces touch at one point, contributing zero volume. We treat tangency as zero overlap.

Additional verification uses four parallel beams with analytically known offsets from a spherical OAR centered at the origin. Both the beam and OAR radii are 15 mm.

| Beam | Offset (mm) | Intersection volume (mm³) | Initially active | Reconsideration rank |
| ---- | ----------: | ------------------------: | ---------------- | -------------------: |
| 1    |           0 |                14137.1669 | No               |                    3 |
| 2    |          20 |                 2811.6034 | No               |                    2 |
| 3    |          35 |                         0 | Yes              |                    — |
| 4    |          25 |                  768.7604 | No               |                    1 |

The centered beam covers the entire sphere, while beam 3 has no intersection. The remaining volumes are obtained numerically. The blocked beams are correctly ranked in the order 4, 2, 1, from smallest to largest intersection volume.

The disk intersection utility is also tested against analytical cases involving disjoint disks, complete containment, partial overlap, external tangency and identical disks. These checks are included in `tests/test_safety.py`.

Comparison against the previous implementation at beam diameters of 26, 28, 30, 32 and 34 mm confirmed identical active masks and safety rankings. The maximum absolute intersection volume difference across these comparisons was 3.73 × 10⁻¹¹ mm³.

The PDF marks 15 mm at half maximum and 22.5 mm at zero response. The initial screen uses the half-maximum radius, giving 122 active beams and 79 blocked. A27 is the first to reconsider (2.94 mm³) and E06 the last (13,385.23 mm³). Every slice loses or maintains shared area as d increases, explaining the ordering. Positive intersections are sorted from smallest to largest for reconsideration. The full-support alternative blocks all 201 because the largest possible offset through the focus is √1400 mm, less than 15 + 22.5 mm. Retain the full radial profile for dose calculations. The geometric ranking alone cannot establish compliance with the OAR limit.

Run `python safety_demo.py` to regenerate the chart and `beam_safety.csv`. Rank 1 is the first blocked beam to reconsider. Empty ranks denote initially active beams.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
