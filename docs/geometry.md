# Beam geometry for the course simulation

The assignment fixes the isocenter I = (−30,60,0) mm, five rings, 201 rays, and the head semiaxes (80,100,80) mm. Planning uses aligned MRI and Gamma Knife frames. Do not repeat the initial registration rotation.

The ring angles, pitches and slot gaps follow [Al-Dweri and Lallena, Fig. 2 and Table 2](https://arxiv.org/pdf/physics/0406142), with a 401 mm source radius. They are checked against the course's interactive 3D scene (Gamma-Knife-Interacive-3D-Scene.html). Its 201 beam sources, read into [material/scene_beams.csv](../material/scene_beams.csv), sit 401 mm from the focus on rings at polar angles 54°, 61.5°, 69°, 76.5° and 84° with 35, 39, 39, 44 and 44 beams. `tests/test_geometry.py` confirms that `beams()` reproduces every direction, in the same order, to better than 10⁻⁸. The scene draws its focus at (−32.34, 57.29, 0) mm, but the assignment's parameters place the PTV center at (−30, 60, 0) mm, which is used here. Directions do not depend on the focus.

|Ring|Count|Elevation|Polar angle from superior|First azimuth|Pitch|Omitted slots|
|---|---:|---:|---:|---:|---:|---|
|A|44|6°|84°|266.25°|7.5°|7,18,31,42|
|B|44|13.5°|76.5°|266°|8°|7|
|C|39|21°|69°|261°|9°|6|
|D|39|28.5°|61.5°|255.5°|9°|6|
|E|35|36°|54°|260°|10°|5|

Interpret the first azimuth as slot 1, so φ = φ₁ − (i−1) pitch. Retain the gaps when numbering. The azimuth is measured in the MRI XY plane from +X (patient right) toward +Y (anterior), and e is the elevation above the axial plane. The outward vector is v = (cos e cos φ, cos e sin φ, sin e). The source is S = I + 401v and the inward direction is u = −v. For E9, φ = 180° and e = 36°, so the source is on the patient's left and u = (0.809017,0,−0.587785). For E18, φ = 90°, giving u = (0,−0.809017,−0.587785). Both have unit norm.

An earlier version negated the X component. That mirrored the helmet left to right, so the ring gaps and the beams that cross the OAR were on the wrong side of the patient. The scene comparison now guards against this.

For head center C and semiaxes a, divide componentwise to get q = (S−C)/a and w = u/a. At contact, |q+tw|² = 1. Write A = w·w, B = q·w, D = q·q−1. The first contact occurs at t = (−B−√(B²−AD))/A. The plus root is the exit. Reject misses, backward rays and interior sources. A tangent gives a single contact. Every modeled entry has a negative direction dot outward normal and precedes the focus.

For a ray from (200,0,0) toward −X, the two roots are 120 and 280 mm. The first point is (80,0,0). From (0,−200,0) toward +Y it is (0,−100,0). In the XZ plane the section is a circle of radius 80 mm. Starting at (120,0,160) and aiming at the origin gives (48,0,64) by scaling the original radius of 200 mm by 0.4.

Run `python geometry_demo.py` for the two rotatable views and CSV export. Run `python -m unittest discover -s tests` for all checks.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
