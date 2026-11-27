#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Monte Carlo coverage check of the Math Null / zero-noise uncertainty model in
dcv_calibration_processor.py (Python 3.8+, standard library only).

Author    : Yunqi Wang <wangyunqi907@gmail.com>
Copyright : Copyright (C) 2026 Yunqi Wang
License   : GNU General Public License v3.0 or later

This program is free software: you can redistribute it and/or modify it under the terms of
the GNU General Public License as published by the Free Software Foundation, either version 3
of the License, or (at your option) any later version. This program is distributed WITHOUT ANY
WARRANTY; see the GNU General Public License for more details. You should have received a copy
of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
SPDX-License-Identifier: GPL-3.0-or-later

For each DUT noise level sigma (in units of the display step d) and each pattern of the
10 copper-short zero readings (still: span = 0, adjacent: span = d, noisy: span > d), the
script simulates complete Math Null gain-point measurements, evaluates them with the
program's own evaluate_point_uncertainty(), and counts how often the reported expanded
uncertainty U_rep covers the actual error of the reported indication error.
Target coverage probability: 95.45 %.

Simulation model (one trial):
  - true zero offset Z ~ Uniform(0, 10 d)
  - zero readings: 10 x round((Z + N(0, sigma)) / d) * d   (Math Null OFF)
  - stored null value: one further reading round((Z + N(0, sigma)) / d) * d
  - 5720A output deviation ~ N(0, u_ref), u_ref = 1-year 95 % spec / 1.96 (as in the program)
  - DUT gain error E ~ Uniform(-5 d, 5 d)
  - 10 gain readings with Math Null ON: round((V + deviation + E + Z + N(0, sigma)) / d) * d - null
  - covered if |mean(gain readings) - V - E| <= U_rep
The same noise sigma is used for zero and gain readings (the least favourable case for the
gain-point noise floor). Each cell is filled by rejection sampling on the zero pattern
(1000 trials, binomial standard error about 0.7 %). Pattern probabilities are computed by
numerical integration; cells with probability below 0.2 % are not simulated. The two test
points are the most quantization-dominated points of the default plan.

Usage (from the repository root):
  python validation/mc_null_model.py
  python validation/mc_null_model.py --out my_table.csv
Runtime is a few minutes. Seeds are fixed, so results are reproducible.
"""
import argparse
import csv
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import dcv_calibration_processor as dcv  # noqa: E402

SEED = 20261127
N_READINGS = 10
N_TRIALS_PER_CELL = 1000
MIN_PATTERN_PROB = 0.002
TARGET_PCT = 95.45
SIGMAS = (0.02, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.2)
POINTS = (("100V", 10.0), ("1000V", 100.0))  # (34401A range, test point in V)
PATTERNS = ("still", "adjacent", "noisy")    # zero span = 0, = d, > d


def _phi(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def pattern_probabilities(sigma, n=N_READINGS, grid=4000):
    """Probabilities of the three zero-reading patterns for noise sigma (in units of d),
    averaged over a true zero offset uniformly distributed within one display step."""
    half_width = int(math.ceil(8.0 * sigma)) + 2
    codes = range(-half_width, half_width + 2)
    still = within_one_step = 0.0
    for i in range(grid):
        z = (i + 0.5) / grid
        p = [_phi((k + 0.5 - z) / sigma) - _phi((k - 0.5 - z) / sigma) for k in codes]
        single = sum(pk ** n for pk in p)                                   # all readings on one code
        pairs = sum((p[j] + p[j + 1]) ** n for j in range(len(p) - 1))     # all on two adjacent codes
        still += single
        within_one_step += pairs - single
    still /= grid
    within_one_step /= grid
    return {"still": still, "adjacent": within_one_step - still, "noisy": 1.0 - within_one_step}


def simulate_cell(range_id, d, v, u_ref, sigma, pattern, rng, n_trials=N_TRIALS_PER_CELL, max_attempts=3000000):
    """Simulate n_trials measurements whose zero readings show the given pattern."""
    n = hits = floor_count = attempts = 0
    sum_u = 0.0
    while n < n_trials:
        attempts += 1
        if attempts > max_attempts:
            raise RuntimeError(f"Pattern {pattern!r} too rare at sigma = {sigma} d.")
        z = rng.uniform(0.0, 10.0 * d)
        codes = [round((z + rng.gauss(0.0, sigma * d)) / d) for _ in range(N_READINGS)]
        span = max(codes) - min(codes)
        if PATTERNS[min(span, 2)] != pattern:
            continue
        zero_v = [c * d for c in codes]
        m0 = sum(zero_v) / N_READINGS
        s0 = 0.0 if span == 0 else math.sqrt(sum((x - m0) ** 2 for x in zero_v) / (N_READINGS - 1))
        null_v = round((z + rng.gauss(0.0, sigma * d)) / d) * d
        deviation = rng.gauss(0.0, u_ref)
        true_error = rng.uniform(-5.0 * d, 5.0 * d)
        readings = [round((v + deviation + true_error + z + rng.gauss(0.0, sigma * d)) / d) * d - null_v
                    for _ in range(N_READINGS)]
        pt = dcv.RawPointData("MC", range_id, "DCV_GAIN", v, v, "SPEC_NOMINAL", readings, True, null_v)
        res = dcv.evaluate_point_uncertainty(pt, 0.2e-6, s0, N_READINGS, span * d)
        u_rep = float(res.expanded_u_reported_dec_v)
        error_of_reported_error = (sum(readings) / N_READINGS - v) - true_error
        n += 1
        hits += abs(error_of_reported_error) <= u_rep
        sum_u += u_rep
        floor_count += any(f.startswith("INFO_NULL_NOISE_GAIN_FLOOR") for f in res.flags)
    return n, hits, sum_u, floor_count


def main():
    parser = argparse.ArgumentParser(description="Monte Carlo coverage check of the Math Null zero-noise model")
    parser.add_argument("--out", default=os.path.join(HERE, "null_model_mc_coverage.csv"), help="Output CSV path")
    args = parser.parse_args()

    columns = ["range_id", "test_point_v", "quant_ratio", "noise_sigma_over_d", "zero_pattern",
               "pattern_probability_pct", "n_trials", "coverage_pct", "coverage_se_pct",
               "mean_u_rep_uv", "gain_floor_applied_pct"]
    rows = []
    probs_by_sigma = {s: pattern_probabilities(s) for s in SIGMAS}
    t0 = time.time()
    print(f"dcv_calibration_processor {dcv.SOFTWARE_VERSION}; target coverage {TARGET_PCT} %")
    for range_id, v in POINTS:
        d = dcv.DUT_34401A_DCV_SPECS[range_id].resolution_v
        u_ref = dcv.calc_5720a_std_uncertainty_v(v)[0]
        quiet = dcv.evaluate_point_uncertainty(
            dcv.RawPointData("Q", range_id, "DCV_GAIN", v, v, "SPEC_NOMINAL", [v] * N_READINGS, True, 0.0),
            0.2e-6, 0.0, N_READINGS, 0.0)
        ratio = round(quiet.quant_ratio, 2)
        rng = random.Random(SEED)
        print(f"\n{range_id} range, {v:g} V: d = {d * 1e6:g} uV, u_ref = {u_ref * 1e6:.2f} uV, quant ratio {ratio}")
        for sigma in SIGMAS:
            probs = probs_by_sigma[sigma]
            weight = weighted = 0.0
            total_trials = 0
            for pattern in PATTERNS:
                p = probs[pattern]
                if p < MIN_PATTERN_PROB:
                    continue
                n, hits, sum_u, floor_count = simulate_cell(range_id, d, v, u_ref, sigma, pattern, rng)
                cov = 100.0 * hits / n
                se = 100.0 * math.sqrt((hits / n) * (1.0 - hits / n) / n)
                rows.append([range_id, v, ratio, sigma, pattern, round(100.0 * p, 3), n, round(cov, 2), round(se, 2),
                             round(sum_u / n * 1e6, 1), round(100.0 * floor_count / n, 1)])
                print(f"  sigma {sigma:4.2f} d  {pattern:8s}  P = {100 * p:6.2f} %  coverage {cov:5.1f} % (SE {se:.1f} %)")
                weight += p
                weighted += p * cov
                total_trials += n
            rows.append([range_id, v, ratio, sigma, "all (probability-weighted)", round(100.0 * weight, 3),
                         total_trials, round(weighted / weight, 2), "", "", ""])
    with open(args.out, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(rows)
    cells = [r for r in rows if r[4] in PATTERNS]
    worst = min(cells, key=lambda r: r[7])
    print(f"\n{len(cells)} cells, {sum(r[6] for r in cells)} trials, {time.time() - t0:.0f} s")
    print(f"lowest cell: {worst[0]} sigma = {worst[3]} d, {worst[4]}: {worst[7]} % (SE {worst[8]} %)")
    print(f"written: {args.out}")


if __name__ == "__main__":
    main()
