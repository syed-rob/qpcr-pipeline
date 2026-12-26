# qpcr-pipeline

A small, tested Python pipeline for QuantStudio qPCR exports: parse the raw
instrument workbook, run quality control, quantify, and produce figures.

It works on SYBR Green runs exported as `.xls` or `.xlsx`. The repository
contains no experimental data: a script generates a made-up run to try it on.

## Why this exists

The instrument's own software gives you a spreadsheet, not an analysis. Each
sheet is buried under dozens of rows of calibration metadata, the Ct column changes
name between firmware versions, re-exporting a run silently produces a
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

## What it checks

| Check | Fails when |
|---|---|
| `replicate_sd` | technical replicates disagree by more than 0.5 cycles |
| `melt_peak` | a well melts far from the run median, or shows a second peak |
| `controls` | a no-template control amplifies before cycle 35 |
| `amp_status` | the instrument could not call amplification |
| `cq_confidence` | the instrument's confidence in a Ct is below 0.80 |
| `annotation` | the plate still carries default `Sample 1` / `Target 1` names |

Thresholds follow the usual MIQE guidance and can all be overridden.

## What it computes

- **Standard curves** — least-squares fit of Ct against log₁₀(copies),
  reporting amplification efficiency as `10^(-1/slope) - 1` and R². A
  perfectly doubling reaction gives a slope of −3.3219 and 100% efficiency.
- **Absolute copy number** — `copies/µL = (ng/µL × 6.022e23) / (bp × 1e9 × 650)`
- **Relative abundance** — `2^-ΔCt` against a reference target
- **Fold change** — `2^-ΔΔCt` (Livak) against a calibrator sample
- **Replicate summaries** — recomputed after QC exclusions, unlike the
  instrument's own Ct Mean, which is fixed at export time

## Figures

Amplification curves on a log axis with the Ct threshold drawn, melt curves
as −dF/dT, mean Ct per sample with replicate error bars (axis inverted, since
a lower Ct means more template), and annotated standard curves. The palette
is Okabe–Ito, so the figures stay readable in greyscale and to colourblind
readers.

## Tests

```bash
pytest
```

37 tests. The expected values for the maths are worked out by hand from the definitions
rather than copied from a previous run, so the tests catch a wrong
implementation and not merely a changed one. For example, a reaction that
doubles each cycle must give exactly 100% efficiency, a Ct one cycle later
must give exactly half the relative abundance, and doubling the amplicon
length must halve the copy number for the same mass of DNA.

## Layout

```
qpcr/
  parser.py    instrument export reader (preamble skipping, Ct aliasing, de-duplication)
  qc.py        quality-control checks, each returning structured flags
  quant.py     standard curves, copy number, ΔCt and ΔΔCt
  plots.py     amplification, melt, Ct and standard-curve figures
scripts/
  analyze_run.py   command-line report over one or more exports
sample_data/
  make_sample.py   writes a made-up export with two planted faults
tests/           37 pytest tests, including an end-to-end run on the made-up export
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
