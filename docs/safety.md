# Geometric screening in the course model

The OAR has center C = (0,50,20) mm and radius R = 15 mm. It lies inside the head because even the upper bound (15/80)² + (65/100)² + (35/80)² is below one. The cylinder extends through the head on both sides of the focus. The complete sphere is downstream of every source, so clipping the cylinder at the source or skin does not alter this overlap.

For a source S and unit direction u the offset d is |(C−S) × u|. Take z along the axis measured from the plane through C. The sphere section has radius a = √(R²−z²). Intersect it with the beam disk of radius r. The area is zero for d ≥ a+r, and π min(a,r)² for d ≤ |a−r|. Otherwise the shared chord lies x = (d²+a²−r²)/(2d) from the first center along the center line. Add two circular segments F(a,x)+F(r,d−x), where F(b,h) = b² arccos(h/b) − h√(b²−h²). Double the integral from z=0 to R. Adaptive quadrature splits at the transitions between regimes. The independent check integrates annular shells instead.

A coaxial beam with r=R covers the whole sphere, 4500π mm³. For r=9 and R=15 subtract the uncovered 12 mm effective-radius term to obtain 4π(15³−12³)/3 = 2196π mm³. At d=30 mm with r=R=15 the surfaces touch at one point, contributing zero volume. We treat tangency as zero overlap.

The PDF marks 15 mm at half maximum and 22.5 mm at zero response. The initial screen uses the half-maximum radius, giving 118 active beams and 83 blocked. A20 is the first to reconsider (2.94 mm³) and E29 the last (13,385.23 mm³). Every slice loses or maintains shared area as d increases, explaining the ordering. Positive intersections are sorted from smallest to largest for reconsideration. The full-support alternative blocks all 201 because the largest possible offset through the focus is √1400 mm, less than 15 + 22.5 mm. Retain the full radial profile for dose calculations. The geometric ranking alone cannot establish compliance with the OAR limit.

Run python safety_demo.py to regenerate the chart and beam_safety.csv. Rank 1 is the first blocked beam to reconsider. Empty ranks denote initially active beams.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
