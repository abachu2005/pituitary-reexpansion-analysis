# Intraoperative pituitary re-expansion

Statistical analysis for a retrospective study of whether surgeon-observed pituitary gland re-expansion is associated with hormonal symptoms documented after endoscopic adenoma surgery. This repository contains analysis code, not the clinical registry.

## Reproduce the manuscript tables

1. Clone the repository and enter its root directory.
2. If you have authorized access to the study workbook, place `Intraoperative Pituitary Expansion.xlsx` in the root, alongside this README. The scripts read the `1130 Pull` worksheet and expect the study snapshot's column names and coding.
3. Create a virtual environment and run the manuscript script. Tested with Python 3.14.7:

   ```sh
   python3 -m venv .venv
   source .venv/bin/activate
   python -m pip install -r requirements.txt
   python paper/analyze.py
   ```

The script writes `paper/manuscript_tables.xlsx` (flow, characteristics, outcomes, model and supplement) and `paper/statistical_report.docx` (draft Methods and Results, tables and references). A rerun replaces those generated files; save annotated copies under different names. The source workbook is read-only from the scripts' perspective.

## Which script should I use?

- [`paper/analyze.py`](paper/analyze.py) is the manuscript pipeline. It defines cohort eligibility, checks record uniqueness and snapshot counts, constructs endpoints, fits models, and generates the two deliverables. Dependencies are pinned in [`requirements.txt`](requirements.txt).
- [`explore_expansion.py`](explore_expansion.py) preserves the earlier exploration. Run `python explore_expansion.py` to print aggregate comparisons. It is not required by the manuscript pipeline.

## Analysis map

The cohort includes nonfunctioning or secreting adenomas, an endoscopic approach without a mixed open route, recurrence coded “no,” and known re-expansion status. The main outcome is `post_presentation___4` (postoperative hormonal-change symptoms); its baseline counterpart is `presentation___5`. The endpoint was selected after initial exploration and is not an adjudicated biochemical deficiency.

The main model estimates risk ratios using modified Poisson regression with robust variance, adjusting for age, sex, secretory status, baseline symptoms, and tumor height. Outputs include absolute risk differences, 95% confidence intervals, missingness, subgroup interactions, and sensitivity analyses. The missing-height analysis uses 50 imputations with a fixed seed. The generated report records the input workbook hash and software versions.

## Working with the registry

The workbook is not downloadable from GitHub. Neither patient-level files nor generated reports are tracked. [`.gitignore`](.gitignore) allows only named source and documentation files; add a new source path there deliberately when extending the analysis. If a different workbook version triggers a cohort-count assertion, reconcile the input version and definitions before comparing results.
