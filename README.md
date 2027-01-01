![qPCR Pipeline: from raw instrument export to checked results](docs/images/cover.png)

# qpcr-pipeline

[![tests](https://github.com/syed-rob/qpcr-pipeline/actions/workflows/tests.yml/badge.svg)](https://github.com/syed-rob/qpcr-pipeline/actions/workflows/tests.yml)

A small, tested Python pipeline for QuantStudio qPCR exports: parse the raw
instrument workbook, run quality control, quantify, and produce figures.

It works on SYBR Green runs exported as `.xls` or `.xlsx`. The repository
contains no experimental data: a script generates a made-up run to try it on.

## How it works

![Export, parse, check, quantify, report](docs/images/pipeline.png)

## Why this exists

The instrument's own software gives you a spreadsheet, not an analysis. Each
sheet is buried under dozens of rows of calibration metadata, the Ct column
changes name between firmware versions, re-exporting a run silently produces a
duplicate file, and the quality problems that matter (replicates that
disagree, two melt peaks where there should be one, a plate still labelled
"Sample 1") are visible only if you go looking. This pipeline reads the
export properly and says plainly what is wrong with the run.

## Install

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

`xlrd<2.0` is required for legacy `.xls` exports and is pinned deliberately:
xlrd 2.x dropped `.xls` support, while pandas 3 refuses xlrd below 2.0.2, so
this package reads the legacy format through xlrd directly rather than
through pandas.

## Use

```bash
python sample_data/make_sample.py
python scripts/analyze_run.py sample_data/synthetic_run.xlsx --outdir figures
```

The made-up run has two deliberate faults, a replicate that disagrees with its
group and a well with a different melt peak, and the report flags both. The
script exits with status 1 when a run has QC failures. Use the path to your
own export to analyse a real run.

Pass several files at once; duplicate exports of the same experiment are
detected by experiment name and read only once.

```python
from qpcr import read_run, run_qc, summarise_replicates

run = read_run("run.xls")
for flag in run_qc(run.results):
    print(flag)
print(summarise_replicates(run.results))
```

## Example output

This is the report for the made-up run:

```text
-- Quality control --
  [FAIL] replicate_sd: demo-1 / gene-A - Ct SD 1.77 cycles across 3 replicates (threshold 0.50); range 17.96-21.05
  [FAIL] melt_peak: B6 - Tm 86.04 C is 6.03 C from the run median (80.01 C); likely a different product
  [WARN] amp_status: B7 - instrument reported 'No Amp'
  [WARN] amp_status: B8 - instrument reported 'No Amp'

  2 failure(s), 2 warning(s).

-- Ct summary --
Sample Name Target Name  ct_mean  ct_sd  n_wells  n_detected  n_undetermined
      blank      gene-A      NaN    NaN        1           0               1
      blank      gene-B      NaN    NaN        1           0               1
     demo-1      gene-A   19.006  1.771        3           3               0
     demo-1      gene-B   19.999  0.091        3           3               0
     demo-2      gene-A   21.890  0.072        3           3               0
     demo-2      gene-B   23.990  0.043        3           3               0
     demo-3      gene-A   25.992  0.070        3           3               0
     demo-3      gene-B   27.974  0.050        3           3               0
```

It also draws four figures. The plate map shows where on the plate the problems
are: the `demo-1 / gene-A` replicates that disagree (A1 to A3), one well with an
odd melt peak (B6), and the two blanks, which should not amplify.

![Plate map coloured by quality-control result](docs/images/plate_map.png)

| Amplification | Melt curves |
|---|---|
| ![Amplification curves](docs/images/amplification.png) | ![Melt curves](docs/images/melt.png) |
| One `demo-1 / gene-A` replicate rises about three cycles after the other two. | Well B6 melts near 86 °C instead of 80 °C, so it holds a different product. |

| Mean Ct by sample | Standard curve |
|---|---|
| ![Mean Ct by sample](docs/images/ct_by_sample.png) | ![Standard curve](docs/images/standard_curve.png) |
| The late replicate shows as a wide error bar on `demo-1`. | A made-up dilution series, fitted with `fit_standard_curve`. |

All of these images come from made-up data. `python docs/make_images.py`
redraws them.

## What it checks

| Check | Level | Raised when |
|---|---|---|
| `results` | fail | the export has no wells, or no Ct column, to check |
| `replicate_sd` | fail | technical replicates disagree by more than 0.5 cycles |
| `melt_peak` | fail | a well melts more than 1 °C from the run median, or shows a second peak |
| `controls` | fail or warn | a no-template control amplifies before cycle 35 (fail), or the run has none (warn) |
| `amp_status` | warn | the instrument could not call amplification |
| `cq_confidence` | warn | the instrument's confidence in a Ct is below 0.80 |
| `annotation` | warn | the plate still carries default `Sample 1` / `Target 1` names |

Thresholds follow the usual MIQE guidance and can all be overridden.
For example, `run_qc(run.results, max_replicate_sd=0.3)` is stricter about replicates.
A misspelled threshold name raises an error.

## What it computes

- **Standard curves** — least-squares fit of Ct against log₁₀(copies),
  reporting amplification efficiency as `10^(-1/slope) - 1` and R². A
  perfectly doubling reaction gives a slope of −3.3219 and 100% efficiency.
- **Absolute copy number** — `copies/µL = (ng/µL × 6.022e23) / (bp × 1e9 × 650)`
- **Relative abundance** — `2^-ΔCt` against a reference target
- **Fold change** — `2^-ΔΔCt` (Livak) against a calibrator sample
- **Replicate summaries** — mean, SD and detected-well count, recomputed from
  the wells you pass in. The instrument's own Ct Mean is fixed at export time,
  so it cannot reflect wells you leave out.

## Figures

Amplification curves on a log axis with the Ct threshold drawn, melt curves
as −dF/dT, mean Ct per sample and target with replicate error bars (axis
inverted, since a lower Ct means more template), a plate map coloured
by quality-control result, and annotated standard curves. Replicate
wells share a colour and one legend entry. The palette is Okabe–Ito, which is designed for colourblind readers.

## Tests

```bash
pytest
```

50 tests, run by GitHub Actions on every push with Python 3.11 and 3.13. The
expected values for the maths are worked out by hand from the definitions
rather than copied from a previous run, so the tests catch a wrong
implementation and not merely a changed one. For example, a reaction that
doubles each cycle must give exactly 100% efficiency, a Ct one cycle later
must give exactly half the relative abundance, and doubling the amplicon
length must halve the copy number for the same mass of DNA.

## Design choices

- **Find the header, don't assume its row.** The number of metadata rows above
  each table varies, so the parser scans for the header.
- **Checks return data.** Each check returns `Flag` objects rather than
  printing, so the same checks serve the command line, a notebook or a test.
- **Exit codes mean something.** The script exits with 1 when a run fails QC,
  so it can gate a larger workflow.
- **Plain functions for the maths.** They take numbers and return numbers, so
  each one can be checked by hand.

## Layout

```
qpcr/
  parser.py    instrument export reader (preamble skipping, Ct aliasing, de-duplication)
  qc.py        quality-control checks, each returning structured flags
  quant.py     standard curves, copy number, ΔCt and ΔΔCt
  plots.py     amplification, melt, Ct, plate-map and standard-curve figures
scripts/
  analyze_run.py   command-line report over one or more exports
sample_data/
  make_sample.py   writes a made-up export with two planted faults
docs/
  make_images.py   redraws every image in this README from made-up data
tests/           50 pytest tests, including an end-to-end run on the made-up export
```

## Data

No real data is included, and `data/` and spreadsheet files are in
`.gitignore`. Everything in `sample_data/` is generated from a fixed random
seed.

## References

- Bustin et al. (2009). The MIQE guidelines: minimum information for
  publication of quantitative real-time PCR experiments. *Clinical Chemistry*
  55(4), 611–622.
- Livak & Schmittgen (2001). Analysis of relative gene expression data using
  real-time quantitative PCR and the 2^−ΔΔCt method. *Methods* 25(4), 402–408.
