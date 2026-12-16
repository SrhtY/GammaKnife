# Gamma Knife radiosurgery simulation

CISC/CMPE 330 • Serhat Yaylacam • Queen’s University

Start with [FINAL_REPORT.pdf](FINAL_REPORT.pdf) for the derivations, numerical checks and limitations. This repository contains a simplified coursework simulation. Its assumptions and outputs are unsuitable for clinical decisions.

![Selected field in MRI coordinates](results/diameters/slices.png)

## Windows quick start

Extract the full ZIP. In the extracted Gamma-Knife folder, open PowerShell or Command Prompt. Python 3.12 with Tk is recommended. No activation, administrator account, Git, onQ session or external data download is needed to run the included results. Installing dependencies initially requires access to PyPI or a local package cache.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe demo_flow.py
```

With an existing Python environment, the short version is

```powershell
python -m pip install -r requirements.txt
python demo_flow.py
```

On macOS or Linux use python3 and the corresponding .venv/bin/python interpreter. A desktop Matplotlib backend such as TkAgg is needed for plot windows. Use the same environment for the commands below.

## Guided demonstration

Press Enter for each default or type q at any terminal prompt. Close each figure window to continue. The demo uses saved fields for longer calculations. It computes registration, profile lookups, beam properties and point doses live. Inputs change the demonstration only.

1. Inspect the fitted transform and its residuals.
2. Enter depth and offset, for example `20 15`, in millimetres.
3. Select a beam such as `A1` or `E7`. Drag the two 3D views to rotate them.
4. Check the selected overlap and initial classification.
5. Enter a point such as `-30 60 0` in MRI coordinates.
6. Compare the selected contribution and active sum for one simulated minute.
7. Compare sampling resolutions and times.
8. Change the plane and slide through sections relative to the focus. Close the viewer for the histograms.
9. Inspect a fixed 30 mm mask by reopening 0 through 79 beams. Then choose a qualifying diameter to inspect its refined results. The final viewer displays the selected 32 mm field. The initial 30 mm comparison uses the common mesh before local refinement.

## Recompute or test

```powershell
python demo_flow.py --no-plots
python demo_flow.py --stage geometry
python demo_flow.py --batch
python -m unittest discover -s tests -v
```

The single-stage names in order are `registration`, `profiles`, `geometry`, `safety`, `distances`, `points`, `sampling`, `analysis`, `adjustment`, `diameter` and `report`. The adjustment stage includes the diameter search. Use `--stage diameter` to rerun only the width comparison and its field. Use `--stage all` or `--batch` to overwrite generated outputs, including the report, without windows. The full run takes longer than the walkthrough. Individual stages use existing upstream results. Run the complete sequence after input changes. Report narrative, comparisons and test expectations are specific to the supplied case.

## Files and assumptions

| Location | Contents |
|---|---|
| [reference](reference/) | Supplied course PDF including the rubric |
| [docs](docs/) | Stage notes, derivations and source assumptions |
| [results](results/) | Lookup tables, per-beam checks, masks, figures and convergence measurements |
| [Baseline](results/baseline/) | 0.5 mm field, dose–volume data and extrema |
| [Adjustment](results/adjustment/) | Fixed 30 mm comparison and its refined checks |
| [Beam diameter](results/diameters/) | [Selected configuration](results/diameters/selected.json), final field, size comparison and sensitivity checks |
| [tests](tests/) | Standard-library unittest suite, including walkthrough and viewer callbacks |

Each field.npz contains x, y and z axes in mm and rate[x index, y index, z index] in Gy/min. NaN marks positions outside the ellipsoid. Use the corresponding metrics.json for the time multiplier. Both large fields are in the ZIP and excluded from Git history. If only the tracked files are available, run the batch command before opening the viewer.

See [diameter analysis](docs/diameter.md) for the scoring rule, profile scaling and search range. Report pages 12–15 contain the final comparison.

The onQ shortcut required authentication and the scene did not render. Its numerical source positions could not be verified. See [geometry notes](docs/geometry.md) for the published substitute and [overlap notes](docs/safety.md) for the half-maximum radius assumption. The supplied PDF and all derived results are intended for private coursework review. No Git remote is configured.
