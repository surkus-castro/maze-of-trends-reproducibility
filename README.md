# Maze of Trends reproducibility

Version v1.06

This repository contains synthetic data, source code, and summary outputs for the original
three-stage instrumented cascade and the uncertainty-propagating comparison in the
revised manuscript. The original and revised experiments are independent runs with
distinct fixed random seeds.

## Software

- [Original instrumented cascade](MoT-instrumented-cascade.py)
- [Evidence revision and paired estimator comparison](MoT-evidence-revision-study.py)
- [Pinned Python dependencies](requirements.txt)

## Data

- [Original cascade replicates (CSV)](MoT-cascade-replicates.csv)
- [Paired comparison replicates (CSV)](MoT-evidence-revision-replicates.csv)

## Results

- [Original cascade summary (JSON)](MoT-cascade-summary.json)
- [Paired comparison summary (JSON)](MoT-evidence-revision-summary.json)
- [SHA-256 checksums](SHA256SUMS.txt)

## Reproduce

Use Python 3.11 or newer. Install the recorded dependency versions:

    python -m pip install -r requirements.txt

Run the experiments in separate directories:

    python MoT-instrumented-cascade.py --output-dir reproduced/initial
    python MoT-evidence-revision-study.py --output-dir reproduced/comparison

Both scripts write plain CSV and JSON results. The comparison includes 30 design cells with 1,000 replicates per cell and evaluates
two estimators on the same data within a cell. The instrument layouts contain stages
numbered 1 through 3. A blank measurement field marks an uninstrumented stage.
Ranks are strict P1 > P3 or P1 < P3, unresolved, or no candidate. Strict ranks when
the generating gains tie count as errors. Coverage is simultaneous across paths
P1–P3. Error rates and empty-set rates use all replicates as the denominator unless
explicitly labeled conditional. The primary contrast between estimators is paired.

The comparison varies partial instrumentation and three error conditions. Stage 1/3
label substitution places the stage 3 mean under stage 1 while preserving its error
draw. The additive error shifts the stage 1 reading by -0.18. Only the clean case
is run for the terminal-only layout because both errors act on a local reading.
The confidence regions assume correctly labeled, centered Gaussian measurement
errors and known standard errors. Contamination cases are tests outside that
calibration model.

To check the distributed files:

    sha256sum -c SHA256SUMS.txt

## Citation and licensing

Cite version v1.06 using [CITATION.cff](CITATION.cff). The Python code is available
under the [MIT License](LICENSE). The synthetic data, summaries, and documentation
are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Attribute these materials to Alexandre Surkus-Castro and identify any changes in
redistributed versions.
