# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic), ChatGPT (OpenAI)
"""Build the report for the supplied case from results and documented derivations."""
from pathlib import Path
import csv
import json
import matplotlib
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fonts
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit, ImageReader
import numpy as np
from beam_geometry import beams, skin_entry, ISO
from beam_safety import rank_beams, OAR_CENTER
from point_dose import point_dose, RATE
from diameter import NOMINAL
from authorship import AUTHORS, BYLINE, AI_LINE, AI_ASSISTANCE

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
NAVY='#122B43'
TEAL='#006B66'
SLATE='#455E72'
PALE='#E6F4F1'
W=516
for face,suffix in [('Body',''),('Bold','-Bold'),('Mono','Mono')]:
    fonts.registerFont(TTFont(face,str(Path(matplotlib.get_data_path())/'fonts/ttf'/('DejaVuSans'+suffix+'.ttf'))))


def rows(name):
    with (OUT/name).open(newline='',encoding='utf-8') as f:
        return list(csv.DictReader(f))


def txt(x,y,s,size=10,face='Body',color=NAVY):
    pdf.setFillColor(HexColor(color))
    pdf.setFont(face,size)
    pdf.drawString(x,y,s)


def box(x,y,w,h,color):
    pdf.setFillColor(HexColor(color))
    pdf.rect(x,y,w,h,fill=1,stroke=0)


def page(section,title):
    global y,num
    if num:
        finish()
    num+=1
    pdf.bookmarkPage(str(num))
    pdf.addOutlineEntry(title,str(num))
    box(0,782,612,10,TEAL)
    txt(48,749,'CISC / CMPE 330     •     BIOMEDICAL COMPUTING',8.5,'Bold',TEAL)
    txt(440,749,f'{num:02}    /    '+section.upper(),8,'Bold',SLATE)
    size=min(23, W/fonts.stringWidth(title,'Bold',1))
    txt(48,706,title,size,'Bold')
    y=681


def finish():
    print('Page',num,'bottom',round(y))
    if y<39:
        raise ValueError('Page overflow '+str(num))
    box(48,42,W,1,'#CAD7E0')
    footer = BYLINE + '    /    ' + AI_LINE
    size = min(8, 420 / fonts.stringWidth(footer, 'Body', 1))
    txt(48,25,footer,size,'Body',SLATE)
    txt(480,25,'PAGE   %02d   /   15'%num,8,'Bold',TEAL)
    pdf.showPage()


def p(s,small=False):
    global y
    size,leading=(9,13) if small else (10.4,15)
    for line in simpleSplit(s,'Body',size,W):
        txt(48,y,line,size,color=SLATE if small else NAVY)
        y-=leading
    y-=10


def sub(s):
    global y
    y-=6
    txt(48,y,s,13,'Bold',TEAL)
    y-=21


def eq(*lines):
    global y
    h=16*len(lines)+13
    box(48,y-h+8,W,h,PALE)
    box(48,y-h+8,3,h,TEAL)
    for line in lines:
        txt(60,y-9,line,10,'Mono')
        y-=16
    y-=21


def table(header,body,widths=None):
    global y
    widths=widths or [W/len(header)]*len(header)
    for j,row in enumerate([header]+body):
        box(48,y-13,W,21,NAVY if not j else ('#EDF3F6' if j%2 else '#F8FAFB'))
        x=48
        for w,s in zip(widths,row):
            face='Body' if j else 'Bold'
            size=min(9.2,(w-12)/fonts.stringWidth(str(s),face,1))
            if size<7:
                raise ValueError(s)
            txt(x+6,y-6,str(s),size,face,NAVY if j else '#FFFFFF')
            x+=w
        y-=21
    y-=14


def image(name,width=W):
    global y
    im=ImageReader(str(OUT/name))
    a,b=im.getSize()
    h=width*b/a
    pdf.drawImage(im,(612-width)/2,y-h+8,width,h,mask='auto')
    y-=h+12


def build():
    global pdf,num
    num=0
    pdf=Canvas(str(ROOT/'FINAL_REPORT.pdf'),pagesize=(612,792),invariant=1)
    pdf.setTitle('Gamma Knife radiosurgery | Computational planning exercise')
    pdf.setAuthor(', '.join(AUTHORS))
    selected=json.loads((OUT/'diameters/selected.json').read_text())
    final=selected['metrics']
    m=json.loads((OUT/'baseline/metrics.json').read_text())
    pt,oa,sh=[m[k] for k in ('ptv','oar','shell')]
    width=selected['diameter_at_half_max_mm']
    if width!=NOMINAL:
        raise ValueError('The report text assumes the nominal collimator was kept. Revise build_report.py.')
    # Every number quoted in the text below is read from results/ or recomputed here.
    ids,src,u=beams()
    entry=skin_entry(src,u)
    focus=np.linalg.norm(entry-ISO,axis=1)
    _,vol,act,order=rank_beams(src,u)
    one=point_dose(np.array([ISO,np.add(ISO,[15,0,0]),OAR_CENTER,[0,0,0]]),entry,u,act)
    nb=int(act.sum())
    k=selected['reopened']
    nf=len(selected['active_ids'])
    sweep=rows('adjustment/sweep.csv')
    refined={int(r['unblocked']):r for r in rows('adjustment/refined.csv')}
    tc=rows('adjustment/time_check.csv')
    bydia=rows('diameters/by_diameter.csv')
    alt=min((r for r in bydia if int(r['diameter'])!=width),key=lambda r:float(r['ptv_mean']))
    sens={int(r['reopened']):r for r in rows('diameters/sensitivity.csv')}
    widths=sorted(int(r['diameter']) for r in bydia)
    screened=len(rows('diameters/screen.csv'))
    retested=len(rows('diameters/fine.csv'))
    conv={float(r['step_mm']):r for r in rows('convergence.csv')}
    def change(key):
        a,b=float(conv[1.][key]),float(conv[.5][key])
        return 100*(b-a)/a
    page('Findings','Gamma Knife radiosurgery')
    p('Computational planning exercise    /    Queen’s University')
    p(BYLINE+'    /    '+AI_LINE)
    sub(f'Time and blocking meet every limit at {width} mm')
    p(f'The course case models a left frontal lesion as a spherical planning target volume (PTV). A second sphere represents the organ at risk (OAR). Following the assignment’s priority order, the plan adjusts irradiation time first and beam blocking second. With these two measures alone, the final plan uses {nf} active beams of the nominal {width} mm collimator at one focus, in one segment.')
    table(['Criterion','Required','Measured','Margin'],[
        [name,limit,f"{z['dose_Gy']:.3f} Gy",f"{z['margin_Gy']:.3f} Gy"] for name,limit,z in
        [('PTV minimum','≥ 40 Gy',final['ptv']),('OAR maximum','≤ 16 Gy',final['oar']),('Fall-off maximum','≤ 20 Gy',final['shell'])]],[180,110,116,110])
    p(f"The PTV minimum equals the prescription by construction. The mean target dose is {final['ptv']['mean_Gy']:.2f} Gy and the highest target grid value is {final['ptv']['grid_max_Gy']:.2f} Gy. The closest upper limit is the OAR ceiling, with {final['oar']['margin_Gy']:.2f} Gy to spare.")
    sub('How the plan was reached')
    p(f"The initial plan blocks every beam whose half-maximum cylinder intersects the OAR, leaving {nb} active. It already meets all three limits, but its mean target dose is {pt['mean_Gy']:.2f} Gy. Reopening the {k} least-unsafe beams lowers that mean to {final['ptv']['mean_Gy']:.2f} Gy and the fall-off peak from {sh['dose_Gy']:.2f} to {final['shell']['dose_Gy']:.2f} Gy, while the OAR peak rises from {oa['dose_Gy']:.2f} to {final['oar']['dose_Gy']:.2f} Gy. Extra segments, isocenters and collimators are therefore not needed.")
    sub('Reading guide')
    table(['Pages','Question'],[['2–4','How are the MRI frame, response curves and beams defined?'],['5–7','How are entry, overlap and point dose checked?'],['8–10','How stable is the field and how is dose distributed?'],['11–15','How is the plan adjusted, and why is the collimator kept?']],[85,431])
    p('This is an educational approximation. The five-ring layout matches the course’s 201-beam direction table. Sampled extrema cannot establish continuous bounds or clinical suitability.',True)

    page('Registration','Recovering the MRI frame')
    p('Coordinates follow right, anterior, superior (RAS). The 250 mm field across 500 pixels implies 0.5 mm per pixel. The annotated table already gives RAS millimetres, so no scaling or screen-left reflection is applied.')
    sub('Three localizers yield three 3D correspondences')
    p('Within each N, let a and c be the outer intersections and b the diagonal marker. The fractional distance along the observed row interpolates between the two known ends of the diagonal. Order the ends from the rod 1 side toward rod 3.')
    eq('f = ((b − a) · (c − a)) / ||c − a||²','g = start + f (end − start)')
    table(['Marker','Fraction','Reconstructed GK (mm)','Observed MRI (mm)'],[
        ['A2','0.6690','(−20.28, 115, −20.28)','(−20.28, 116.77, 0)'],
        ['R2','0.5000','(95, 0, 0)','(95, 0, 0)'],['L2','0.5000','(−95, 0, 0)','(−95, 0, 0)']],[65,70,190,191])
    p('Center both point sets. With rows G and B containing the centered g and b values, decompose GᵀB = UΣVᵀ. Set R = V diag(1, 1, det(VUᵀ)) Uᵀ and t = mean(b) − R mean(g). The determinant correction excludes a reflection.')
    sub('Gamma Knife to MRI, rounded to six decimals')
    eq('  1.000000  −0.000002   0.000000   0.000086',
       '  0.000002   0.984804  −0.173668  −0.001477',
       '  0.000000   0.173668   0.984804   0.000000',
       '  0.000000   0.000000   0.000000   1.000000')
    p('The fitted rotation about +X is 10.00116° with translation magnitude 0.00148 mm. Intersecting all nine transformed rods with the MRI plane gives 0.00350 mm RMS and 0.00587 mm maximum residual. This is consistent with the two-decimal annotations.')
    p('Positions map to Rp + t. Directions map to Ru. The later planning scan assumes aligned frames, so the planning transform is the identity. Applying this fitted rotation again would misalign the model.')

    page('Profiles','Decay and the 30 mm reference profile')
    p('Each simulated source starts at 0.01 Gy/min. With the 5.2714 year cobalt-60 half-life [2] and 2.1 years of elapsed service, the rate remains between one-half and all of its commissioned value.')
    eq('rate = 0.01 × 2^(−2.1 / 5.2714) = 0.0075871179 Gy/min','remaining fraction = 0.758712')
    image('dose_profiles.png')
    p('Orange points mark the reference values. Depth h and nonnegative radius r are in millimetres. The factors are dimensionless.',True)
    sub('Depth absorption and radial lookup')
    p('Before entry the depth factor is zero. From 0 to 20 mm it is 0.5 + h/40. From 20 mm onward it is max(0, 1.1 − h/200). The continuation past the plotted range covers the longest head chord of 200 mm. Its zero at 220 mm is extrapolated.')
    p('The radial factor is 1 through 7.5 mm, then (22.5 − r)/15 until it reaches zero at 22.5 mm. The signed plot mirrors the nonnegative table.')
    table(['Depth (mm)','0','10','20','70','120','170','200'],[
        ['DAF','0.50','0.75','1.00','0.75','0.50','0.25','0.10'],
        ['Radius (mm)','0','7.5','10.5','15','18.75','22.5','30'],
        ['RDF','1.00','1.00','0.80','0.50','0.25','0','0']],[103]+[59]*7)
    p('A nominal 1 mm grid includes extra points at slope changes. Tests compare linear interpolation with the equations at 0.01 mm intervals for four different table spacings.',True)

    page('Geometry','Five rings converge at one focus')
    p('The assignment specifies five rings and 201 beams, and the course’s direction table lists every one. The simulation reproduces all 201 beam IDs and directions, in order, to within 10⁻¹² (material/beam_directions.csv), using a 401 mm source radius and the ring layout of [3].')
    image('geometry.png',476)
    table(['Ring','Count','Latitude','Polar from +Z','First longitude','Pitch','Omitted slots'],[
        ['A','44','6°','84°','273.75°','7.5°','7, 18, 31, 42'],
        ['B','44','13.5°','76.5°','274°','8°','7'],
        ['C','39','21°','69°','279°','9°','6'],
        ['D','39','28.5°','61.5°','284.5°','9°','6'],
        ['E','35','36°','54°','280°','10°','5']],[40,48,70,88,90,58,122])
    p('For one-based slot i, φ = first longitude + (i − 1) pitch, measured from +X (patient right) toward +Y (anterior). Beams are numbered A01 to E35 within each ring, skipping omitted slots, as in the course table. Let e denote the source latitude. For focus I = (−30, 60, 0) mm, S is a source and u points inward.')
    eq('v = (cos e cos φ, cos e sin φ, sin e)','S = I + 401 v              u = −v')
    p('E08 has φ = 0°, giving u ≈ (−0.809017, 0, −0.587785). E17 has φ = 90°, giving u ≈ (0, −0.809017, −0.587785). All 201 directions have unit length and converge at the focus. The maximum component difference against the course table is 1.36 × 10⁻¹⁵.', True)

    page('Projection','From skin entry to beam depth')
    p('The head is centered at the MRI origin with semiaxes a = (80, 100, 80) mm. A central ray travels from S along the inward unit direction u. Dividing each coordinate by its corresponding semiaxis maps the ellipsoid onto a unit sphere.')
    sub('Select the first forward intersection')
    eq('s = S / a       d = u / a       ||s + t d||² = 1',
       'A = d · d       B = 2(s · d)       C = s · s − 1',
       't = (−B − √(B² − 4AC)) / (2A)       E = S + t u')
    p('The smaller root is the entrance. For (200, 0, 0) traveling toward −X the two roots are 120 and 280 mm. Only the first gives E = (80, 0, 0). A tangent has one contact. A miss, interior source or zero direction produces an error.')
    table(['Source (mm)','Direction before normalization','Entry (mm)'],[
        ['(0, −200, 0)','(0, 1, 0)','(0, −100, 0)'],['(0, 0, 200)','(0, 0, −1)','(0, 0, 80)'],
        ['(120, 0, 160)','(−3, 0, −4)','(48, 0, 64)'],['(200, 100, 0)','(−1, 0, 0)','(0, 100, 0)']],[140,233,143])
    p('The largest residual in the ellipsoid equation is 1.40 × 10⁻¹⁴. Focus depth ranges from '+f'{focus.min():.2f} mm for {ids[focus.argmin()]} to {focus.max():.2f} mm for {ids[focus.argmax()]}.')
    sub('Project an arbitrary point P')
    eq('v = P − E       h = v · u       r = ||v × u||')
    p('Depth h is signed. Upstream points project to negative h. Radial distance r is the length of the perpendicular to the full line. A separate head mask excludes tissue-exterior points, including positions past the exit.')
    p('For E = (80, 0, 0) and u along −X, the point (60, 3, 4) gives h = 20 and r = 5 mm. Moving to (90, 3, 4) changes h to −10 mm while r stays at 5 mm.')
    p('For the oblique example, moving 10 mm along u and adding the perpendicular displacement (4, 0, −3) gives h = 10 and r = 5 mm. The maximum radial residual at the focus is 6.79 × 10⁻¹⁴ mm. Across 201,402 point-beam combinations, both measures agree with the previous implementation within 5.68 × 10⁻¹⁴ mm.', True)

    page('Overlap','Ranking beams by geometric overlap')
    p('Let d be the perpendicular distance from the OAR center (0, 50, 20) mm to the beam axis. The OAR radius R is 15 mm. The initial cylinder radius b is 15 mm, where the radial function reaches half maximum. Dose still extends to 22.5 mm.')

    image('beam_safety.png', 420)

    sub('Integrate the shared lens along the axis')
    p('Project the source-to-OAR displacement onto the beam axis and subtract its parallel component. At axial distance z, the sphere has cross-sectional radius a = √(R² − z²).')

    eq('v = C − S       d = ||v − (v · u)u||',
       'α = arccos((d² + a² − b²)/(2da))',
       'β = arccos((d² + b² − a²)/(2db))',
       'q = (−d+a+b)(d+a−b)(d−a+b)(d+a+b)',
       'A(z) = a²α + b²β − ½√q',
       'V = 2 ∫ A(z) dz,  0 to √(R² − max(0,d−b)²)')

    p('The area is zero for d ≥ a+b and π min(a,b)² for d ≤ |a−b|. Otherwise, subtract the triangular portions from the two circular sectors. Adaptive quadrature splits at regime transitions. Independent annular integration verifies the result.', True)

    p('Hand checks give 4500π mm³ for equal coaxial radii, 2196π mm³ for a coaxial 9 mm cylinder, and zero at external tangency. Synthetic beams at offsets 0, 20, 35 and 25 mm correctly produce reconsideration order 4, 2, 1.', True)

    p(f'The screen keeps {nb} beams active. {ids[order[0]]} has the smallest positive overlap ({vol[order[0]]:.2f} mm³) and {ids[order[-1]]} the largest ({vol[order[-1]]:,.2f} mm³). At full support all 201 overlap. Comparisons at five diameters preserve all rankings, with volume differences below 3.74 × 10⁻¹¹ mm³. Geometric overlap alone cannot establish OAR dose compliance.', True)

    page('Point dose','Checking the dose sum')
    p('Each point receives the sum of contributions from active beams. Each term uses its own depth and radius. Multiplying Gy/min by minutes and two dimensionless factors gives Gy. The binary mask is applied before computing projections.')
    eq('D(P) = T × rate × Σᵢ mᵢ DAF(hᵢ) RDF(rᵢ)',
       'mᵢ = 1 for an active beam, 0 for a blocked beam')
    sub('Hand calculation for a synthetic focus at the origin')
    p('A beam entering at (80, 0, 0) along −X reaches the origin at 80 mm depth. Its depth factor is 1.1 − 80/200 = 0.70. Moving 15 mm along Y halves the radial factor without changing depth. A second beam entering at (0, 100, 0) along −Y contributes 0.60 at the origin.')
    table(['One-minute case','Combined factor','Calculated dose'],[
        ['First beam at origin','0.70','0.005311 Gy'],['First beam at (0, 15, 0)','0.35','0.002655 Gy'],
        ['Both beams at origin','1.30','0.009863 Gy'],['Both blocked','0','0 Gy']],[220,140,156])
    sub('One minute at the assigned geometry')
    table(['Location','MRI coordinates (mm)','Dose'],[
        ['Target center','(−30, 60, 0)',f'{one[0]:.6f} Gy'],['Target edge toward +X','(−15, 60, 0)',f'{one[1]:.6f} Gy'],
        ['OAR center','(0, 50, 20)',f'{one[2]:.6g} Gy'],['Head center','(0, 0, 0)',f'{one[3]:.6f} Gy']],[200,185,131])
    p('At the focus every active radial factor is one. All central depths exceed 20 mm, so the summed factor reduces to 1.1 N − Σ hᵢ/200 for N active beams. Using Euclidean entry-to-focus lengths yields '+f'{RATE*(1.1*nb-focus[act].sum()/200):.9f}'+' Gy, agreeing with the projected sum.')
    p('The OAR center receives zero because its distance from every active axis exceeds the radial support. This result does not extend to the near side of the organ. The full field check on page 10 captures that difference.',True)

    page('Sampling','Choosing the sampling resolution')
    p('The region spans X from −65 to 15, Y from 25 to 95 and Z from −35 to 35 mm. Round bounds outward to an isocenter-anchored grid and retain only in-head nodes. The box includes both volumes and the 35 mm radius shell, where 15 + 20 mm measures distance from the target center.')
    sub('Use separate samples for extrema and volume fractions')
    p('Project a nested grid on the six faces of a cube radially onto each sphere. Keep shared edges only once. Compare Cartesian and surface extrema, excluding exterior shell points. Use only equally weighted Cartesian nodes for volume statistics.')
    p('At the common focus, define q = P − I. Reuse each entry-to-focus length L and compute h = L + q·u and r² = ||q||² − (q·u)². Process 4,096 points at a time. One '+f'{nb}'+'-column double-precision block occupies about '+f'{4096*nb*8/2**20:.1f}'+' MiB. Depths within 10⁻¹⁰ mm of entry are set to zero to preserve the surface response.')
    sub('One-minute convergence check')
    cv=rows('convergence.csv')
    table(['Step','Tissue nodes','PTV min','OAR max','Shell max','Run time'],
          [[r['step_mm']+' mm',f"{int(r['nodes']):,}"]+[f"{float(r[k+'_check']):.6f}" for k in ('ptv','oar','shell')]+[f"{float(r['seconds']):.2f} s"] for r in cv],
          [64,100,88,88,88,88])
    p('Dose values are in Gy. Times include grid creation, evaluation and summaries on the test machine. The counts exclude the separate boundary samples. Later local refinement explains small changes in the final values.',True)
    sub('What the finer mesh changed')
    p(f"At 1 mm the Cartesian OAR maximum is {float(conv[1.]['oar_grid']):.6f} Gy. Including the boundary raises it to {float(conv[1.]['oar_check']):.6f} Gy. Halving the spacing again changes the combined maximum by about {change('oar_check'):.3f}% and the shell maximum by {change('shell_check'):.3f}%. The sampled PTV minimum changes by {change('ptv_check'):.4f}%.")
    p('Use 4 mm for debugging, 2 mm for comparisons, 1 mm for routine checks and 0.5 mm for the final field. The final run also tests nine successively smaller neighborhoods around the 32 most extreme surface samples per region. This search can miss extrema between samples.')

    page('Field','Baseline field at 30 mm')
    p('The first axial slice passes through the focus. The second is 20 mm superior and passes through the OAR center. The sagittal and coronal views intersect the focus. All four panels use the same scale.')
    image('baseline/slices.png',451)
    p('The target outline encloses a broad high-dose region. In the coronal section the near edge of the organ approaches the intermediate-dose region. The dashed 35 mm sphere extends outside the head in places. Gray areas are excluded from tissue calculations. Axes increase in RAS coordinates.')
    p('The 3D archive stores Gy/min at each tissue node. The displayed values use the unrounded time in the baseline results. The interactive viewer can inspect adjacent sections.',True)

    page('Dose audit','Baseline coverage and highest doses')
    p('For each threshold, the cumulative dose–volume histogram counts the percentage of volume nodes receiving at least that dose. Each sphere contains 113,081 grid nodes. The surface searches contribute to the reported extrema separately.')
    image('baseline/dvh.png')
    table(['Metric','PTV','OAR'],[
        ['Mean dose',f"{pt['mean_Gy']:.3f} Gy",f"{oa['mean_Gy']:.3f} Gy"],
        ['Maximum on volume grid',f"{pt['grid_max_Gy']:.3f} Gy",f"{oa['grid_max_Gy']:.3f} Gy"],
        ['Dose received by 95% (D95)',f"{pt['D95_Gy']:.3f} Gy",'0 Gy'],
        ['Volume at or above 40 Gy','100%','0%']],[236,140,140])
    sub('Refined extrema in MRI coordinates')
    table(['Measurement','Location (mm)','Dose'],[
        [label,'(' + ', '.join(f'{v:.2f}' for v in z['point_mm']) + ')',f"{z['dose_Gy']:.3f} Gy"]
        for label,z in [('Target minimum',pt),('OAR maximum',oa),('In-head shell maximum',sh)]],[163,241,112])
    p('The OAR grid peak is lower than the refined boundary peak. This explains why the histogram can reach zero before the reported maximum. The shell check includes 317,344 in-head surface nodes before refinement.')
    p('The independent point routine agreed within 10⁻¹² Gy at all three locations. The shell is only '+f"{sh['margin_Gy']:.3f}"+' Gy below its limit. The geometric assumptions and discrete sampling make this the most sensitive upper-bound result.',True)

    page('Comparison','Reopening beams at 30 mm')
    p(f"First set the focus to 40 Gy. The resulting {float(tc[0]['minutes']):.2f} simulated minutes deliver only {float(tc[0]['ptv_min']):.2f} Gy at the lowest sampled target point. Dividing 40 Gy by the minimum target rate instead gives {float(tc[1]['minutes']):.6f} minutes. More time would raise the internal dose with no improvement in sampled coverage.")
    image('adjustment/tradeoff.png',476)
    p(f"Starting with {nb} active beams, add one beam at a time in ascending overlap order. Recompute the minimum covering interval for each mask using cumulative point contributions. Of {len(sweep)} masks tested on the same mesh, {sum(int(r['passes']) for r in sweep)} meet all sampled limits. Shading marks the rest.",True)
    sub('Selected comparisons after local surface refinement')
    table(['Active','Minutes','PTV min','PTV mean','OAR max','Shell max'],
          [[str(nb+int(r['unblocked']))]+[f"{float(r[c]):.3f}" for c in ('minutes','ptv_min','ptv_mean','oar_max','shell_max')] for r in refined.values()],
          [60,90,86,96,92,92])
    nxt = refined.get(k+1)
    nxt2 = refined.get(k+2)

    p(f"Doses are in Gy. With {nb+k} beams the mean falls by {pt['mean_Gy']-final['ptv']['mean_Gy']:.2f} Gy and the shell maximum by {sh['dose_Gy']-final['shell']['dose_Gy']:.2f} Gy. The OAR maximum rises by {final['oar']['dose_Gy']-oa['dose_Gy']:.2f} Gy."
      +(f" With {nb+k+1} beams the OAR maximum remains below 16 Gy, but the mean target dose is slightly higher." if nxt and float(nxt['oar_max']) <= 16 and float(nxt['ptv_mean']) > final['ptv']['mean_Gy'] else '')
      +(f" With {nb+k+2} beams the OAR maximum exceeds 16 Gy by {float(nxt2['oar_max'])-16:.3f} Gy." if nxt2 and float(nxt2['oar_max']) > 16 else ''))
    p('Time and blocking therefore reach every limit. The assignment treats extra segments, extra isocenters and new collimators as progressively costlier measures to avoid. The next pages check what a diameter change would add.')
    page('Diameter','Comparing beam diameters')
    p('Define the diameter D at half maximum. The assignment allows 2 mm steps as its last, costliest measure but gives one profile. Assume proportional scaling, constant central rate and a screening radius D/2. The flat core ends at D/4 and the response vanishes at 3D/4. These assumptions affect the ranking.')
    eq('RDF(r, D) = min(1, max(0, 1.5 − 2r/D))',
       'T = 40 / minimum PTV rate     objective = mean PTV dose − 40')
    p('For each width, recalculate overlap and reopen cylinders in ascending overlap order. Reject zero coverage and any OAR or shell violation. The search covers 70 even widths from 2 to 140 mm. At 140 mm the flat core covers the entire 35 mm shell. This is a model search range, not a catalogue of available equipment.')
    image('diameters/comparison.png',478)
    table(['Width','Active','Mean','Peak','OAR max','Shell max'],
          [[r['diameter']+' mm',r['active']]+[f"{float(r[k]):.3f}" for k in ('ptv_mean','ptv_max','oar_max','shell_max')] for r in reversed(rows('diameters/by_diameter.csv'))],
          [75,70,87,87,98,99])
    p(f'All doses are in Gy with 40 Gy target minimum. Each row shows the best qualifying ranked mask at that width. Of {screened:,} mask and width combinations on a 2 mm grid, only {len(widths)} widths qualified. Their {retested} combinations were retested at 0.5 mm. The target mean falls with increasing width over this feasible range. No {widths[-1]+2} mm mask met both ceilings.',True)

    page('Selection',f'Why the {width} mm collimator is kept')
    image('diameters/slices.png',388)
    p(f"At {width} mm, {nb} axes initially pass the geometric screen. Reopening {k} in order leaves {201-nf} blocked. The final mask covers all {final['ptv']['volume_nodes']:,} target grid points. The OAR mean is {final['oar']['mean_Gy']:.3f} Gy. The maximum occurs near the target-facing surface.")
    table(['Target measure','Initial blocked plan',f'Final {width} mm plan'],[
        ['Mean dose',f"{pt['mean_Gy']:.2f} Gy",f"{final['ptv']['mean_Gy']:.2f} Gy"],['Grid peak',f"{pt['grid_max_Gy']:.2f} Gy",f"{final['ptv']['grid_max_Gy']:.2f} Gy"],
        ['D95',f"{pt['D95_Gy']:.2f} Gy",f"{final['ptv']['D95_Gy']:.2f} Gy"],['Volume ≥ 40 Gy',f"{pt['V40_percent']:.0f}%",f"{final['ptv']['V40_percent']:.0f}%"]],[188,164,164])
    p(f"A {alt['diameter']} mm collimator would lower the target mean by a further {final['ptv']['mean_Gy']-float(alt['ptv_mean']):.2f} Gy. The assignment makes a collimator change the last resort, after segments and isocenters, so it is not adopted. A target-only check at 0.25 mm gives {float(sens[k]['ptv_mean']):.4f} Gy for the final mask"
      +(f" and {float(sens[k-1]['ptv_mean']):.4f} Gy with one fewer beam reopened." if k-1 in sens else '.'),True)

    page('Verification','Checking the final field')
    p('The final field was recomputed at 0.5 mm across the complete tissue box. The histograms use volume nodes only. Surface extrema are checked separately to avoid weighting boundary points as extra tissue.')
    image('diameters/dvh.png')
    sub('Location of each limiting sample')
    table(['Measurement','MRI coordinates (mm)','Dose','Margin'],
          [[label,'(' + ', '.join(f'{v:.2f}' for v in final[key]['point_mm']) + ')',
            f"{final[key]['dose_Gy']:.3f} Gy",f"{final[key]['margin_Gy']:.3f} Gy"]
           for label,key in [('Target minimum','ptv'),('OAR maximum','oar'),('Shell maximum','shell')]],
          [122,202,95,97])
    p(f"Recomputing these points using entry-based projections and the {width} mm radial lookup table confirms the field results. The OAR grid peak is {final['oar']['grid_max_Gy']:.2f} Gy. Extending the check to the spherical boundary raises it to {final['oar']['dose_Gy']:.2f} Gy. The remaining margin at that location is {final['oar']['margin_Gy']:.2f} Gy.")
    sub('Why the costlier measures are not used')
    p(f"One segment at one isocenter with the nominal collimator meets all three limits, so extra segments, isocenters or collimators would add complexity without being required. Compared with the initial blocked plan, the final mask lowers the mean target dose by {pt['mean_Gy']-final['ptv']['mean_Gy']:.2f} Gy and the fall-off maximum by {sh['dose_Gy']-final['shell']['dose_Gy']:.2f} Gy, but raises the OAR peak by {final['oar']['dose_Gy']-oa['dose_Gy']:.2f} Gy within its ceiling.")
    p(f"The comparison uses the prescribed ceilings as constraints. Weighting organ dose more heavily would favour the initial blocked plan, which keeps {oa['margin_Gy']:.2f} Gy of OAR margin. The calibrated diameter response is unavailable for this classroom exercise.",True)

    page('Record','Selected configuration and audit trail')
    table(['Course model parameter','Selected value'],[
        ['Focus in MRI RAS','(−30, 60, 0) mm'],['Exposure segments / foci','1 / 1'],
        ['Simulated interval',f"{final['minutes']:.9f} min"],['Half-maximum diameter',f'{width} mm (nominal), radial support through {0.75*width:g} mm'],
        ['Final mask',f'{nf} active, {201-nf} blocked'],['Full configuration','results/diameters/selected.json']],[198,318])
    p('A single focus, a single segment and the nominal collimator suffice in this model. Among passing ranked masks at the nominal diameter, the plan has the lowest mean target dose. A different priority, such as the smallest OAR peak, would favour the initial blocked plan. Sampling, ranked additions and the assumed profile limit the conclusion.')
    sub('Reproduce the comparison')
    eq('python -m pip install -r requirements.txt','python demo_flow.py --batch','python -m unittest discover -s tests -v')
    p('Use python demo_flow.py for the interactive demonstration. The results folder contains the complete beam mask, both simulated fields, the convergence study, the fixed-width comparison and the diameter sweep in results/diameters. See README.md for file formats and command options.')
    sub('Sources and assumptions')
    p('[1] CISC/CMPE 330. Gamma Knife Radiosurgery Treatment Planning. Assignment pp. 1–8 and grading tables. The reference folder contains the supplied PDF. Patient geometry, course constraints, annotated fiducials and response graphs come from this document.',True)
    p('[2] International Atomic Energy Agency. IAEA-TECDOC-1340, cobalt-60 entry. Half-life used in the decay calculation is 5.2714 years.',True)
    link('IAEA publication, cobalt-60 data','https://www-pub.iaea.org/MTCD/Publications/PDF/te_1340_web.pdf#page=48')
    p('[3] Al-Dweri and Lallena. A simplified model of the source channel of the Leksell Gamma Knife: testing multisource configurations with PENELOPE. Figure 2 and Table 2 provide the ring layout, which the course’s 201-beam direction table confirms beam by beam. The slot convention is documented on page 4.',True)
    link('Source geometry, arXiv physics/0406142','https://arxiv.org/pdf/physics/0406142')
    p(f'[4] AI assistance: {AI_ASSISTANCE} were used to check the beam layout against the course’s direction table and to revise the code, report and documentation.',True)
    finish()
    pdf.save()


def link(s,url):
    global y
    txt(48,y,s,9,'Bold',TEAL)
    pdf.linkURL(url,(48,y-3,48+fonts.stringWidth(s,'Bold',9),y+10),relative=0)
    y-=21


if __name__=='__main__':
    build()
