# DDF | Gastrointestinal sparing in pancreatic radiotherapy

Reproducibility materials for **Does gastrointestinal sparing with two-state planning persist on a third contour set in pancreatic radiotherapy?**

This repository reproduces the analysis from **archived candidate scores and dose–volume summaries**. It reselects four plans for each of 38 patients, recalculates paired statistics and draws the study figures. It runs locally without an API key, a solver or access to clinical systems. The reference tables are validation targets. They are never used to draw the figures.

## Run

Use 64-bit Python 3.12. From the repository root on Windows in PowerShell, run

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run.py
```

On Linux or macOS, run

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run.py
```

Keep assertions enabled and leave the CSV files unchanged. After installation the analysis needs no network. A successful run ends with **PASS**. It creates or overwrites derived files under `results/`. Running the same command again requires no cleanup. Font rendering can vary across platforms. Numerical validation uses the CSV outputs.

## What to inspect

| Study item | Files generated under results/ |
|---|---|
| Cohort and design | See data/PATIENT_FLOW.csv and the checks in src/selection.py |
| Tables 1 and 2, crossover, sensitivity cohorts | paired_statistics.csv, CROSSOVER.csv, paired_76.csv |
| S1–S3, absolute endpoints, contrasts, constraints | absolute_arms.csv, third_state.csv, geometry.csv, library_partition.csv |
| S4–S5, contour distances and spatial contributions | distance_spearman.csv, volume_asymmetry.csv, volume_loo.csv, zones_check.csv |
| S6, threshold volumes | paired_statistics.csv, volume_identity.csv, component_patient.csv |
| S7, equal and patient-specific mixing | events.csv, paired_S2.csv, mixture_S2.csv, component_stats.csv, component_joint.csv |
| S8, target rescoring | target_estimates.csv, target_patients.csv, target_switches.csv, target_contrast_shift.csv |
| Figures | figures/ contains Figures 1–4, S1, a graphical summary and plot data |

The analysis checks the 152 selections, all 456 plan–state records, paired contrasts, decomposition identities, mixture volumes, 5,676 target checks and 11 reference tables. For the primary 37 patients, the stomach/duodenum crossover J is 2.586 Gy and the change in C minus PRV from S1 to S2 is +1.889 Gy. The corresponding small-bowel values are 2.330 and +1.163 Gy. The two contrasts have different signs and interpretations. See [the data dictionary](DATA.md).

## Scope

S2 was previously disclosed and excluded from the four selection objectives. All S2 findings are exploratory. Mixing and target rescoring were post hoc. These results cannot support patient care, clinical feasibility or treatment delivery.

The starting point is scored plans. No DICOM images, source patient identifiers, masks, fluences, dose matrices, plan-generation software or clinical logs are included. The code cannot reconstruct contour registration, voxel mapping, spatial attribution from raw voxels, the seed or the solver. Historical mapping checks and case replays are reported in the supplement. The geometry and spatial calculations here use the archived counts and contributions. Target rescoring keeps the original candidate libraries.

## Source and attribution

Hong J, Reyngold M, Crane C, Cuaron J, Hajj C, Mann J, Zinovoy M, Yorke E, LoCastro E, Apte AP, Mageras G. (2021). *Breath-hold CT and cone-beam CT images with expert manual organ-at-risk segmentations from radiation treatments of locally advanced pancreatic cancer* [Data set]. The Cancer Imaging Archive. [doi:10.7937/TCIA.ESHQ-4D90](https://doi.org/10.7937/TCIA.ESHQ-4D90). Source collection PANCREATIC-CT-CBCT-SEG, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Collection paper](https://doi.org/10.1038/s41597-022-01758-9).

Study-specific changes include composite contours, a surrogate target, modeled plans, coded case and candidate labels and tabulated numerical derivatives. TCIA and the original investigators do not endorse these analyses. The source attribution applies to the source material. No separate software license is granted here.
