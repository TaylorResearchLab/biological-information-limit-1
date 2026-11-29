#!/usr/bin/env python3
"""Reproduce the WT/rpsD stage-information sensitivity analysis (Python 3, stdlib).

Source: Zaher & Green (2010), doi:10.1016/j.molcel.2010.06.009,
Table 1, UUC initiation complexes. Starts at formed codon recognition.
The printed plus/minus amounts define independent sensitivity intervals, not CIs.
"""
import json
from math import isclose, log2

# (observed GTP rate, half-width, dissociation rate, half-width), by input class.
DATA = {
    "WT": ((25, 1.8, .50, .007), (1.2, .12, 47, 2.1), (.048, .052)),
    "rpsD": ((31, 1.5, .43, .002), (3.9, .25, 4, .1), (.046, .054)),
}
COGNATE_FP = (.9, 1.0)


def passage(g, dg, k, dk):
    return ((g-dg)/(g-dg+k+dk), (g+dg)/(g+dg+k-dk))


def entropy(row):
    return -sum(x * log2(x) for x in row if x > 0)


def mutual_information(c, n):
    return entropy([(x+y)/2 for x, y in zip(c, n)]) - (entropy(c)+entropy(n))/2


def binary_mi(c, n):
    return mutual_information((c, 1-c), (n, 1-n))


def added_information(c, n, bc, bn):
    # I(S;F|A): joint stage record minus the early record. Both use
    # equal input weights at codon recognition, not at proofreading.
    joint = mutual_information((1-c, c*(1-bc), c*bc), (1-n, n*(1-bn), n*bn))
    return joint - binary_mi(c, n)


def analyze(c_rates, n_rates, bn):
    c, n = passage(*c_rates), passage(*n_rates)
    bc = COGNATE_FP
    fc, fn = (c[0]*bc[0], c[1]*bc[1]), (n[0]*bn[0], n[1]*bn[1])
    # The conditional gain is nondecreasing in each entry mass
    # (the derivative is proportional to a KL divergence), increasing in
    # bc and decreasing in bn over these intervals where bc > bn.
    return {
        "cognate_passage": c, "near_cognate_passage": n,
        "initial_bits": (binary_mi(c[0], n[1]), binary_mi(c[1], n[0])),
        "final_bits": (binary_mi(fc[0], fn[1]), binary_mi(fc[1], fn[0])),
        "added_bits": (added_information(c[0], n[0], bc[0], bn[1]),
                       added_information(c[1], n[1], bc[1], bn[0])),
    }


def endpoint_witnesses(c, n):
    """Two realizations of the same terminal law; not claimed extremal."""
    all_early = (c, n, 1., 1.)
    all_late = (1., 1., c, n)
    for a, b, x, y in (all_early, all_late):
        assert isclose(a*x, c) and isclose(b*y, n)
    return {"final_bits": binary_mi(c, n),
            "all_early_added_bits": added_information(*all_early),
            "all_late_added_bits": added_information(*all_late)}


def main():
    results = {name: analyze(*inputs) for name, inputs in DATA.items()}
    witnesses = {}
    for name, (c_rate, n_rate, bn) in DATA.items():
        c, _, k, _ = c_rate
        n, _, j, _ = n_rate
        witnesses[name] = endpoint_witnesses(c/(c+k)*.95, n/(n+j)*(sum(bn)/2))
        assert isclose(witnesses[name]["all_early_added_bits"], 0., abs_tol=1e-12)
        assert isclose(witnesses[name]["all_late_added_bits"], witnesses[name]["final_bits"])
    assert results["rpsD"]["added_bits"][0] > results["WT"]["added_bits"][1]
    assert max(x["final_bits"][0] for x in results.values()) < min(x["final_bits"][1] for x in results.values())
    print(json.dumps({"stage_constrained": results, "endpoint_only_witnesses": witnesses}, indent=2))


if __name__ == "__main__":
    main()
