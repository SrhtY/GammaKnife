# Registration

The input MRI table on page 2 is already expressed in RAS millimetres. The 0.5 mm pixel spacing only applies to raw pixels. Each localizer row is ordered by markers 1, 2, 3. Compute the fraction along the outer-marker line by projecting the middle marker onto it. Apply the fraction to the matching diagonal endpoints ordered from the side of rod 1 to that of rod 3. This reverses the two lateral diagonal endpoint lists relative to the printed start/end order.

Fit the proper rigid map between the three interpolated frame points and the three measured diagonal markers. Transform all nine rod segments and find where their MRI z coordinates cross zero. The residuals test geometric agreement with the same scan used for estimation. Identity and translated 90-degree synthetic cases independently check the transformation convention. Positions use the complete homogeneous transform and directions use its rotation only. The planning scan has coincident frames.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
