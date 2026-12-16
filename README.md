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

Each row is preserved from its original simulation run. The CSV files are
partitioned by the generating gain scenario.

| Study | Separated gains | Close gains | Tied gains | Rows per file |
| --- | --- | --- | --- | ---: |
| Original cascade | [CSV](MoT-cascade-replicates-separated.csv) | [CSV](MoT-cascade-replicates-close.csv) | [CSV](MoT-cascade-replicates-tie.csv) | 12,000 |
| Paired comparison | [CSV](MoT-evidence-revision-replicates-separated.csv) | [CSV](MoT-evidence-revision-replicates-close.csv) | [CSV](MoT-evidence-revision-replicates-tie.csv) | 20,000 |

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

Both scripts write plain CSV and JSON results. To regenerate the published CSV
partitions:

    python split_replicates.py reproduced/initial/MoT-cascade-replicates.csv reproduced/initial
    python split_replicates.py reproduced/comparison/MoT-evidence-revision-replicates.csv reproduced/comparison

The comparison includes 30 design cells with 1,000 replicates per cell and evaluates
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
