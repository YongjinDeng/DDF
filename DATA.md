# Reading the analysis tables

CSV headers are case sensitive. Patient and patient denote the same study key. Identifiers D01–D38 preserve the deterministic resampling order. Vector is the within-patient lexical rank of the original fluence digest. It preserves the tie rule without releasing vectors or their hashes. Never join Vector across patients without the patient key.

## Design

* PRIMARY37 excludes one interrupted generation with uncertain cumulative solver time. FULL38 includes it. SENS35 excludes two further development cases. These groups overlap.
* S0 is planning CT. S1 and S2 use the respective CBCT contours within the supplied volume of interest and the planning contours outside. Density and the surrogate target remain fixed.
* A_P0 (P0), P1, B_PRV0 (B or PRV) and C_AVERAGE (C) select by H plus Q0, Q1, Q_PRV or (Q0 + Q1)/2. H is the target penalty. Each Q is an organ penalty. PRV uses a 5 mm expansion of S0. GenerationArm denotes origin, which may differ from selection.
* half_C averages the PRV and C fluences. half_P0 averages PRV and P0. HybridLine (H in measures.csv) has a patient-specific fraction. GuardedLine and GuardedC are supplementary exploratory controls.
* Stomach includes the first two duodenal segments. Bowel denotes the remaining small bowel. D05 or D0p5cc is the fourth-highest dose in Gy on a 0.125 cc voxel grid. V29, V30 and V31 are volumes in cc at or above the threshold in Gy. Vbar averages V(t) over 29–31 Gy. TargetV35_pct uses 35.625 Gy. Lung V20 uses percent.

## Data inputs

| CSV base name | Unit and contents |
|---|---|
| PATIENT_FLOW | 38 patients and cohort flags |
| CANDIDATE_BANK | 1,936 eligible patient–candidate rows, including 1,892 in PRIMARY37 |
| FROZEN_PLAN_PROVENANCE | 152 original winners, indexed by patient and selection rule |
| FINAL_PLAN_STATE_MATRIX | 456 patient–plan–state rows with dose and eligibility checks |
| FLOOR_EXCESS, DECOMPOSITION | State-specific observed minimum Fhat, selected value M, excess Ehat and changes from S0 to S1 |
| counts | Target T, target intersections with bowel TB and stomach TS and both TBS, fixed coverage overlaps KB and KS in voxels |
| ct_geometry | Pairwise distances in mm. Three rows with empty masks have missing distances |
| zones | Region volumes in cc, D0.5cc contributions in Gy and volumes reaching 30 Gy only under C (added30) or only under PRV (removed30) |
| outcomes | Archived endpoints including guarded controls. segment_bound_cc is the common above-threshold volume of PRV and C |
| measures | S0/S1 controls, threshold volumes and effective beamlet counts |
| all_comparisons_input | PRV, C, equal mix and HybridLine on all three states |
| target3/ | Target variants in mm, eligibility metrics, recorded selections, grouped checks and paired contrasts. Unsupported patients have no selected vector |

## Estimands and checks

J is half the sum of P1 minus P0 on S0 and P0 minus P1 on S1. A positive value favors matching. A(s) is C minus PRV within state s. A positive A(S2) minus A(S1) indicates reduced relative sparing. The positive reductions in volume_identity.csv use reference minus mixture. The signed contrasts in mixture_S2.csv use mixture minus reference. Joint event flags use a numerical tolerance of 1e−9 for decreases. Strict component comparisons use unrounded values. The 0.5 Gy flag is descriptive.

The bootstrap resamples whole patients with replacement 20,000 times using NumPy default_rng(20261213) in sorted patient order. Intervals are unadjusted percentile intervals. Spearman ranks are recomputed on complete pairs in each resample. The comparison against reference/ uses absolute and relative tolerances of 1e−9. The manifest covers distribution files. run.py verifies data and reference checksums if the manifest is present.
