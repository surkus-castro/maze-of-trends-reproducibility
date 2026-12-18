"""Monte Carlo experiment for two parallel routes with the same signature."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.special import ndtr, ndtri

SCENARIOS = {'Separated': 0.40, 'Close': 0.08, 'Tie': 0.0}
TERMINAL = (16, 64, 256, 1024)
LOCAL = (0, 4, 16, 64, 256, 1024)
S, R, THRESHOLD = 1.4, -0.2, 1.2
TERMINAL_SD, LOCAL_SD, BIAS = 0.30, 0.35, -0.10
# Three unit-variance increments with lag-k correlation 0.5**k.
EVENT_SD = np.sqrt(5.5)
SEED = 260418
REPLICATES = 10_000

def probability(mean):
    return ndtr((mean - THRESHOLD) / EVENT_SD)

def gain_bounds_p(sl, su, rl, ru, pl, pu):
    """Sharp extrema over the box in (terminal sum, third gain, local gain)."""
    lo, hi = sl + rl, su + ru
    def at(gain):
        midpoint = np.clip(THRESHOLD + gain/2, lo, hi)
        return (probability(lo) - probability(lo - gain),
                probability(hi) - probability(hi - gain),
                probability(midpoint) - probability(midpoint - gain))
    return np.minimum.reduce(at(pl)), np.maximum.reduce(at(pu))

def gain_bounds_q(sl, su, rl, ru, pl, pu):
    """The other route has gain s-p and its suppression leaves p+r."""
    def at(s, p):
        midpoint = np.clip(THRESHOLD - (s+p)/2, rl, ru)
        return (probability(s + rl) - probability(p + rl),
                probability(s + ru) - probability(p + ru),
                probability(s + midpoint) - probability(p + midpoint))
    return np.minimum.reduce(at(sl, pu)), np.maximum.reduce(at(su, pl))

def simulate_cell(gap, nt, nl, draws, bias):
    p = (S + gap) / 2
    k = 3 if nl else 2
    critical = ndtri((1 + 0.95**(1/k))/2)
    ts = TERMINAL_SD / np.sqrt(nt)
    shat = S + ts * draws[0]
    rhat = R + ts * draws[1]
    sl, su = shat - critical*ts, shat + critical*ts
    rl, ru = rhat - critical*ts, rhat + critical*ts
    shape = shat.shape
    full = probability(S + R)
    truth_p = full - probability(S + R - p)
    truth_q = full - probability(p + R)
    if nl:
        ls = LOCAL_SD / np.sqrt(nl)
        phat = p + bias + ls * draws[2]
        pl, pu = phat - critical*ls, phat + critical*ls
        ap_lo, ap_hi = gain_bounds_p(sl, su, rl, ru, pl, pu)
        aq_lo, aq_hi = gain_bounds_q(sl, su, rl, ru, pl, pu)
        lower, upper = 2*pl - su, 2*pu - sl
        above, below = lower > 0, upper < 0
        includes_p = (pl <= p) & (p <= pu)
    else:
        # With no bound on either signed gain, each path can absorb any share.
        # The probability bounds below are infimum/supremum (open at the ends).
        ap_lo = aq_lo = probability(sl + rl) - 1
        ap_hi = aq_hi = probability(su + ru)
        above = below = np.zeros(shape, dtype=bool)
        includes_p = np.ones(shape, dtype=bool)
    covered = ((ap_lo <= truth_p) & (truth_p <= ap_hi) &
               (aq_lo <= truth_q) & (truth_q <= aq_hi))
    joint = (sl <= S) & (S <= su) & (rl <= R) & (R <= ru) & includes_p
    assert np.all(covered[joint]), 'Projection lost a model in the confidence box'
    assert np.all(ap_lo <= ap_hi) and np.all(aq_lo <= aq_hi)
    correct = above if gap else np.zeros(shape, dtype=bool)
    wrong = below if gap else (above | below)
    unresolved = ~(above | below)
    assert np.all(correct.astype(int) + wrong + unresolved == 1)
    # Marginal forecast band uses the terminal readings alone (s+r).
    forecast_delta = ndtri(.975)*np.sqrt(2)*ts
    widths = probability(shat+rhat+forecast_delta) - probability(shat+rhat-forecast_delta)
    stats = {}
    for name, mask in [('correct_rank',correct),('wrong_rank',wrong),
                       ('unresolved',unresolved),('joint_coverage',covered),
                       ('primitive_box_coverage',joint)]:
        rate = float(mask.mean())
        stats[f'{name}_pct'] = round(100*rate, 6)
        stats[f'{name}_count'] = int(mask.sum())
        stats[f'{name}_mcse_pp'] = round(100*np.sqrt(rate*(1-rate)/mask.size), 6)
    stats['median_avg_contribution_width_pp'] = round(
        100*float(np.median((ap_hi-ap_lo+aq_hi-aq_lo)/2)), 6)
    stats['median_terminal_forecast_width_pp'] = round(100*float(np.median(widths)), 6)
    return stats

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    rng = np.random.default_rng(SEED)
    # Common random numbers across sample sizes and bias conditions within
    # each gain regime. Replicates within each design cell are independent.
    rows = []
    for scenario, gap in SCENARIOS.items():
        draws = rng.standard_normal((3, REPLICATES))
        for nt in TERMINAL:
            for nl in LOCAL:
                for label, bias in [('Clean', 0), ('Biased', BIAS)][:1+bool(nl)]:
                    row = dict(scenario=scenario, gain_difference=gap,
                               terminal_pulses=nt, local_pulses=nl, evidence=label,
                               local_bias=bias, replicates=REPLICATES)
                    row.update(simulate_cell(gap,nt,nl,draws,bias))
                    rows.append(row)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir/'MoT_Parallel_Routes_Results.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

if __name__ == '__main__':
    main()
