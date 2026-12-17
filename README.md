# Gamma Knife Radiosurgery

This is a Python simulation of Gamma Knife radiosurgery treatment planning for CISC 330 at Queen’s University. The project registers the Gamma Knife frame to MRI coordinates, models 201 beams and compares how beam diameter and blocking affect dose in the target and the nearby organ at risk.

[Simulated dose in axial, sagittal and coronal MRI views](results/diameters/slices.png) ([image](results/diameters/slices.png))

## Run the project

With Python installed, run these commands from the repository root.

```bash
python -m pip install -r requirements.txt
python demo_flow.py
```

The default demo is a nine-stage terminal walkthrough. Press Enter to advance or `q` to exit. Close each figure window to return to the terminal. Choose a depth and radial offset, a beam ID, an MRI point, a number of beams to reopen and a beam diameter at the prompts. In the slice viewer, select a plane and move the slider to explore the dose distribution. The walkthrough reads the saved dose fields and diameter comparisons, so you can present it without waiting for another simulation. Use `python demo_flow.py --no-plots` for a text-only walkthrough.

To regenerate results without prompts or windows, use `python demo_flow.py --batch`. To regenerate one stage, use a command such as `python demo_flow.py --stage diameter`. Run `python demo_flow.py --help` for all stage names.

Run the test suite with `python -m unittest discover -s tests -v`. It covers MRI registration, beam geometry, overlap volumes, point doses, spatial sampling, diameter comparisons and the interactive walkthrough.

The write-ups in [docs](docs/) explain the derivations and modelling assumptions. The report uses the text in [build_report.py](build_report.py) and the saved figures and tables in [results](results/). After editing the report or regenerating results, rebuild it with `python build_report.py`.

## Explore the implementation

| **Task** | **Implementation** | **Output or derivation** |
|---|---|---|
| Gamma Knife to MRI registration | [registration.py](registration.py) | [Coordinate transform](docs/registration.md) and [fiducial residuals](results/registration.txt) |
| Cobalt-60 decay and dose profiles | [dose_tables.py](dose_tables.py) | [Dose curves](results/dose_profiles.png), [depth table](results/DAF.csv) and [radial table](results/RDF.csv) |
| Beam directions and skin entry | [beam_geometry.py](beam_geometry.py) and [geometry_demo.py](geometry_demo.py) | [Five-ring geometry](results/geometry.png) and [entry coordinates](results/beams.csv) |
| Beam safety and blocking | [beam_safety.py](beam_safety.py) and [safety_demo.py](safety_demo.py) | [Overlap calculation](docs/safety.md) and [beam ranking](results/beam_safety.csv) |
| Radial distance and skin depth | [beam_distances.py](beam_distances.py) and [distance_demo.py](distance_demo.py) | [Projection geometry](docs/distances.md) and [distance checks](results/beam_distances.csv) |
| Single-beam and combined point dose | [point_dose.py](point_dose.py) and [point_demo.py](point_demo.py) | [Hand calculations](docs/point_dose.md) and [individual contributions](results/point_contributions.csv) |
| 3D sampling | [sampling.py](sampling.py) | [Sampling strategy](docs/sampling.md) and [resolution comparison](results/convergence.csv) |
| Dose distribution and analysis | [dose_analysis.py](dose_analysis.py) and [dose_figures.py](dose_figures.py) | [Baseline slices](results/baseline/slices.png) and [dose-volume histograms](results/baseline/dvh.png) |
| Beam blocking and diameter selection | [adjustment.py](adjustment.py) and [diameter.py](diameter.py) | [Blocking comparison](results/adjustment/tradeoff.png), [diameter comparison](results/diameters/comparison.png) and [selected configuration](results/diameters/selected.json) |

The [full assignment report](FINAL_REPORT.pdf) contains the derivations and results for all nine stages. Its first page maps the main questions to the sections that answer them. Pages 11–15 adjust the plan with irradiation time and beam blocking, in the assignment's priority order, and explain why the nominal 30 mm collimator is kept. The [source layout](docs/geometry.md) is checked beam by beam against the course's 201-beam direction table ([material/beam_directions.csv](material/beam_directions.csv)). The [diameter response](docs/diameter.md) is a coursework approximation.

Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal

AI assistance: Claude (Anthropic)
