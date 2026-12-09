# Revision verification — November 29 pipeline

This is a staged repository update, not a final publication archive. No experimental values, fitted coefficients, kinetic equations or threshold constants were changed. All six Python scripts are copied byte-for-byte from the November 29 archive; only the step 5 filename was normalized. Steps 1–4 are also byte-identical to the old GitHub package.

## Reproduced threshold results

Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8.

| Series | Day-14 pH < 5.0, original code | Day-14 pH < 4.2, threshold-only comparison |
|---|---:|---:|
| Citric acid | 3.11756465% v/v | 3.94552320% v/v |
| White vinegar | 11.53661644% v/v | No qualifying dose in 0.5–22% v/v |

These are threshold calculations from the same 60-dose curves, not a recalibration or uncertainty interval. The 5.0 results reproduce the rounded values in the manuscript. At 4.2 the citric acid threshold exceeds the experimental TSD of 3.75%. Do not publish the 4.2 comparison as a validated estimate. Step 4 day-1 pH RMSE was 0.40259 (citric acid) and 0.15053 (white vinegar), consistent with the manuscript rounded values.

## Remaining checks before release

- Resolve the MSD threshold discrepancy with the manuscript (Section 2.2.3), figures and SI. Do not simply relabel the pH 5.0 results as pH 4.2.
- Step 4 uses phosphate of 740 mg P/L (~23.9 mmol/L) and dilutes the urine constituents including SID. Step 6 uses 23.0 mmol/L phosphate and does not dilute initial urine-derived SID, TAN or inorganic carbon in `run_dose`; check consistency and recalibrate if the coupled model is revised. Check the concentration basis of the data and model outputs against SI Table S1.
- Step 6 uses the first day-14 threshold crossing on the dose grid; the experimental TSD criterion instead applies to all sampling days. These are distinct checks.
- Original Step 6 comments and diagnostic plots retain older OSD terminology and speculative mechanism statements. Its manuscript figure uses TSD; the README adopts the revised terminology. Do not treat the comments as independent evidence of acid consumption or mechanistic validation.
- Step 4 prints legacy Table S4 rebound diagnostics; current S4 Table reports fitted kinetic parameters and goodness of fit. The old figure numbers and reference numbers in source comments should not be interpreted as current manuscript cross-references.
- The model does not include independent validation or uncertainty intervals for MSD. Full numerical validation and the latest post-edit manuscript have not been independently reconciled.

## Release procedure

After resolving the above, commit the updated repository, remove the obsolete `step5_dose_optimisation.py`, create a new release and a new Zenodo version. Preserve the existing archive history. Update the manuscript Data Availability Statement to the verified version DOI. No external changes were made during package preparation.
