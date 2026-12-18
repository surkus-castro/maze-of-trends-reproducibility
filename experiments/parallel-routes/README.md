# Parallel-route measurement experiment

This Monte Carlo study extends the parallel-route example in Section 2.4 of the manuscript to uncertain terminal responses and noisy local measurements. A unit pulse reaches two routes at lag one and a third, signed route at lag two. The two competing route gains sum to 1.4. Their true difference is 0.40, 0.08 or 0. The third gain is −0.2. The target event is a sum of three future increments exceeding 1.2. The increments have unit Gaussian innovation variances and lag-k correlations of 0.5 raised to k, so their sum has variance 5.5.

## Design

Each simulated terminal pulse measures the first two response coefficients with independent Gaussian measurement errors of standard deviation 0.30 per coefficient. Each local pulse measures one competing route gain with independent Gaussian measurement errors of standard deviation 0.35. Simulation uses the sufficient sample means of these readings. Terminal sample sizes are 16, 64, 256 and 1,024. Local sample sizes are 0, 4, 16, 64, 256 and 1,024. In the stress test the local readout has an additive bias of −0.10. The inference procedure continues to assume a centered local readout. There are 72 clean cells and 60 paired bias cells, each with 10,000 replicates. Common random numbers pair measurement budgets and evidence conditions within each gain scenario. Counts across cells therefore include paired evaluations.

The fitting model allows each route gain to be signed and unbounded. Terminal observations alone identify the sum of the two competing gains, leaving their allocation free. The third route enters the event probability and is estimated from terminal observations. The reported simultaneous contribution coverage refers to the two competing routes.

## Inference

The 95% confidence box uses the product calibration for the two or three independent Gaussian sample means, with known measurement standard errors. The sign of the contribution contrast equals the sign of twice the first competing gain minus the terminal sum. Its minimum and maximum over the box are computed directly. A strict order is declared only when this range excludes zero. Under a true tie, either strict order is an error.

For each route, the contribution is the change in event probability under term suppression. The script computes sharp extrema over the box. For the first route, the extrema use the endpoints of its gain interval, with the full mean evaluated at its interval endpoints and the stationary point when admissible. For the other route, monotonicity fixes the terminal sum and local gain at opposing endpoints, and the third gain is evaluated at its endpoints and the admissible stationary point. Without local readings, the contribution ranges use sharp infima and suprema over unrestricted allocations. The forecast interval is a separate 95% interval computed from the terminal sum of coefficients and mapped to event probability.

These are model-based probability contrasts. The study measures robustness to a specific unmodeled readout bias under one network and one event.

## Reproduce

Requires Python with NumPy, SciPy and Matplotlib.

```bash
python simulate.py --output-dir reproduced
python plot.py --output-dir reproduced
```

The aggregate CSV reports counts, percentages, Monte Carlo standard errors in percentage points and interval widths. The PDF contains two figures and a table of selected design cells. PNG exports are included in the plotting script output.
