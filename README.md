# SURF dose model

Companion simulation code for **Urine as an alternative flush medium for portable toilets: Acid stabilization, bacterial inactivation, and predictive modelling**.

SURF (stabilized urine reuse for flushing) is a proposed configuration for portable urine-diverting toilets. This repository models pH, urea and total ammonia nitrogen (TAN) during 13 days of urine storage (days 1–14) with citric acid or white vinegar. The storage data comprise one reactor per treatment and three analytical replicates. The two acid series used separately collected urine pools.

**Revision status:** November 29 simulation pipeline, prepared for repository update. The original numerical model and data are preserved. The coupled model currently uses a day-14 pH criterion of 5.0, whereas the revised manuscript specifies 4.2. See `VALIDATION.md` before citing or archiving this package as the final manuscript version.

## Contents

| File | Purpose |
|---|---|
| `step1_data_foundation.py` | Embedded measured pH, urea and TAN means and SDs; measured curves |
| `step2_urease_kinetics.py` | Urea kinetics fitted using measured pH |
| `step3_ammonia_nitrogen.py` | TAN kinetics and partial nitrogen accounting |
| `step4_titration_v2.py` | Charge balance, day-1 pH predictions and sensitivity analysis |
| `step5_pH_prediction.py` | Latest day-1 pH figure design (manuscript Fig 7; legacy filename `Fig6_dose_pH`) |
| `step6_dose_optimisation.py` | Coupled dose model and latest urea retention figure (manuscript Fig 8; legacy filename `Fig7_model_dose`) |
| `run_on_colab.ipynb` | Notebook running the six steps in order |
| `check_thresholds.py` | Reproduce the two threshold scenarios without modifying the model |
| `reference_figures/` | Original PNG and TIFF figures supplied in the November 29 archive |
| `VALIDATION.md` | Verification results and unresolved discrepancies |

## Run locally

Keep the scripts together in one directory. Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8 were used for the threshold check. Install dependencies and run the following commands from the repository root:

```sh
python -m pip install -r requirements.txt
python step1_data_foundation.py
python step2_urease_kinetics.py
python step3_ammonia_nitrogen.py
python step4_titration_v2.py
python step5_pH_prediction.py
python step6_dose_optimisation.py
python check_thresholds.py
```

Close plot windows to continue if using an interactive desktop backend. Step 4 produces an older diagnostic pH figure; step 5 overwrites its PNG with the revised design and also writes a TIFF. The PDF from step 4 retains the older design. Step 6 writes PNG, TIFF and PDF files. File numbers in the scripts predate the current manuscript numbering. The supplied reference figures are kept separately from regenerated outputs. Step 5 attempts system font installation if Arial is missing; install Arial or Liberation Sans in advance if this is unsuitable for your environment. Arial is preferred for matching the original figure typography.

## Google Colab

Open `run_on_colab.ipynb` and run all cells. If testing the ZIP before uploading to GitHub, upload and extract the package into the Colab runtime, then change the working directory to the extracted repository root. The notebook clones the public repository only if the local scripts are not already present.

## Parameters and use with other urine compositions

Default kinetic parameter values are pinned in steps 2 and 3. Step 6 also uses pinned acid-loss parameters. The model is calibrated, not independently validated. To adapt the model, replace the storage data, reassess urine composition and acid stock concentrations, refit the kinetic and acid-loss parameters, and check the pH criterion, dilution treatment and predictive performance against independent storage data. Changing `REFIT` alone does not recalibrate all components. Temperature is not an explicit model input. Step 5 contains fixed rounded plotting values for the original dataset; regenerate those inputs from step 4 for a different dataset.

The experimentally tested stabilizing doses (TSDs) are 3.75% v/v citric acid and 15% v/v white vinegar. The model estimates are not experimentally validated doses. No uncertainty intervals are assigned in this version.

## Citation and license

Cite the manuscript when published and the matching archived repository version. The earlier archive is https://doi.org/10.5281/zenodo.23375194; it is not the archive of this updated package. Code is distributed under the existing MIT License (`LICENSE`).
