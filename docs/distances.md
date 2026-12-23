# Radial distance and signed depth

All inputs share MRI RAS coordinates in millimetres. Let E be the central skin entry and u the inward direction normalized to unit length. The displacement from entry to the point of interest P is v = P−E. The signed beam depth is h = v·u. The radial distance is calculated using the cross product, r = ‖v × u‖. Since u has unit length, the cross product magnitude equals the perpendicular distance from P to the beam axis. Radial distance is unchanged when E is replaced by another point on the same line, but depth must be measured relative to the skin entry.

A negative depth indicates a projection upstream of entry. Zero depth identifies the plane perpendicular to the axis through E. A positive depth alone does not prove that the point lies within the head. Keep signed depths for lookup and test the head boundary separately. The functions accept a single point, paired arrays, or points[:, None, :] against an array of beams.

For E = (80,0,0) and u = (−1,0,0), P = (60,3,4) projects to (60,0,0). Thus h = 20 and r = √(3²+4²) = 5 mm. Moving to (90,3,4) leaves r unchanged and gives h = −10 mm.

For E = (48,0,64) and u = (−3,0,−4)/5, ten millimetres along u gives Q = (42,0,56). A perpendicular displacement (4,0,−3) produces P = (46,0,53). Its dot product with u after subtracting E gives (6+44)/5 = 10 mm. The offset has length 5 mm.

Run `python distance_demo.py` for the exported checks. Tests compare radial distances calculated relative to the skin entry with those calculated relative to the source, and verify the identity r²+h² = ‖P−E‖². All 201 entry points yield zero for both measures. At the common isocenter, the maximum radial distance was 6.79 × 10⁻¹⁴ mm. All beam depths were positive and matched the Euclidean distances from their respective skin entry points to the isocenter.

Additional analytical verification covered on-axis and off-axis points, upstream points, translated entry points, non-unit directions and diagonal beams. All seven cases matched their expected results.

Numerical compatibility with the previous projection-based implementation was verified across 1,002 points and 201 beams, totaling 201,402 point-beam combinations. The maximum absolute differences in both radial distance and beam depth were 5.68 × 10⁻¹⁴ mm.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
