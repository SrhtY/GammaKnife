# Dose factors for the classroom simulation

Run `python dose_tables.py --step-mm 1` to print both tables and regenerate the CSV files and comparison figure. The orange dots show the reference values from HW-Gamma-Knife pp. 5–6. The lines use the interpolated tables.

With t in years, the reference rate per beam is 0.01 × 2^(−t/5.2714) Gy/min. At 2.1 years this yields 0.0075871179 Gy/min. It lies between the commissioning rate and half that rate, as expected before one half-life. The half-life comes from [IAEA TECDOC-1340, Co-60](https://www-pub.iaea.org/MTCD/Publications/PDF/te_1340_web.pdf#page=48).

For signed axial depth d in mm, DAF is zero before entry, 0.5 + d/40 from 0 through 20 mm, then max(0, 1.1 − d/200). The last line continues the slope through (20, 1) and (120, 0.5) beyond the plotted range to cover the head's 200 mm maximum chord. The zero at 220 mm is extrapolated.

For perpendicular distance r in mm, RDF is one through 7.5 mm, (22.5 − r)/15 to 22.5 mm and zero thereafter. The 30 mm full width at half maximum differs from the 45 mm full support. Both factors are dimensionless. A signed display offset is converted to its absolute value before radial lookup.

The requested step is a maximum spacing. Inserting the knots preserves each linear segment exactly up to floating-point rounding. Independent piecewise formula checks cover 0.01 mm increments at four table resolutions. These tests verify the simplified model only.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
