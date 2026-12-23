# Beam geometry for the course simulation

The assignment fixes the isocenter I = (−30,60,0) mm, five rings, 201 rays, and the head semiaxes (80,100,80) mm. Planning uses aligned MRI and Gamma Knife frames. Do not repeat the initial registration rotation.

The ring angles, pitches and slot gaps follow [Al-Dweri and Lallena, Fig. 2 and Table 2](https://arxiv.org/pdf/physics/0406142), with a 401 mm source radius. The course's 201-beam direction table (Gamma_Knife_201_Beam_Directions_Longitude_Latitude.xlsx, with its matching 3D plot) gives the reference. Its IDs, source longitudes and latitudes and unit directions are copied into [material/beam_directions.csv](../material/beam_directions.csv). The sources sit 401 mm from the isocenter on rings at polar angles 84°, 76.5°, 69°, 61.5° and 54° with 44, 44, 39, 39 and 35 beams. `tests/test_geometry.py` confirms that `beams()` reproduces every ID and direction, in the same order, to within 10⁻¹². The table places the isocenter at the origin. Here it sits at the PTV center (−30, 60, 0) mm from the assignment's parameters. Directions do not depend on the focus.

|Ring|Count|Latitude|Polar angle from superior|First longitude|Pitch|Omitted slots|
|---|---:|---:|---:|---:|---:|---|
|A|44|6°|84°|273.75°|7.5°|7,18,31,42|
|B|44|13.5°|76.5°|274°|8°|7|
|C|39|21°|69°|279°|9°|6|
|D|39|28.5°|61.5°|284.5°|9°|6|
|E|35|36°|54°|280°|10°|5|

Interpret the first longitude as slot 1, so φ = φ₁ + (i−1) pitch. The longitude is measured in the MRI XY plane from +X (patient right) toward +Y (anterior), and e is the source latitude above the axial plane. Beams are numbered consecutively within each ring, skipping the omitted slots, so ring A runs A01 to A44 as in the course table. The outward vector is v = (cos e cos φ, cos e sin φ, sin e). The source is S = I + 401v and the inward direction is u = −v. For E08, φ = 0° and e = 36°, so the source is on the patient's right and u = (−0.809017,0,−0.587785). For E17, φ = 90°, giving u = (0,−0.809017,−0.587785). Both have unit norm.

The earlier course 3D scene (Gamma-Knife-Interacive-3D-Scene.html) drew the helmet mirrored left to right relative to this table. The table supersedes it, so the layout follows the table and the test compares against it.

For head center C and semiaxes a, transform the ray into ellipsoid-scaled coordinates using s = (S−C)/a and d = u/a, with componentwise division. At the intersection, ‖s+td‖² = 1. Expanding gives the quadratic equation At² + Bt + C₀ = 0, where A = d·d, B = 2(s·d), and C₀ = s·s−1. The discriminant is Δ = B²−4AC₀. The first intersection occurs at t = (−B−√Δ)/(2A), giving the skin entry point E = S+tu. The larger root corresponds to the exit point. Reject misses, backward rays and interior sources. Small floating-point errors in the discriminant are handled using a numerical tolerance. A tangent gives a single contact.

For a ray from (200,0,0) toward −X, the two roots are 120 and 280 mm. The first point is (80,0,0). From (0,−200,0) toward +Y it is (0,−100,0). In the XZ plane the section is a circle of radius 80 mm. Starting at (120,0,160) and aiming at the origin gives (48,0,64) by scaling the original radius of 200 mm by 0.4.

Additional verification confirmed that all 201 beam directions have unit length, all sources are 401 mm from the isocenter, and all beam axes converge at the isocenter. Comparison against the course direction table gave a maximum absolute component difference of 1.36 × 10⁻¹⁵. All 201 calculated skin entry points lie on the ellipsoid, on their corresponding beam axes, and between the source and isocenter. The maximum ellipsoid surface equation residual was 1.40 × 10⁻¹⁴.

Run `python geometry_demo.py` for the two rotatable views and CSV export. Run `python -m unittest discover -s tests` for all checks.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
