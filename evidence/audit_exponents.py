#!/usr/bin/env python3
"""Check finite exponent and moment identities for the product-rigidity paper.

Run with Python 3 and SymPy: python audit_exponents.py
"""
from fractions import Fraction as Q
from pathlib import Path
import json

import sympy as sp


def exponents(n, m, p):
    lam = (p + n * (1 - p / 2)) / (m * p + n)
    theta = 2 * (1 - lam) / p
    return {
        "n": n,
        "m": str(m),
        "p": str(p),
        "lambda": str(lam),
        "theta": str(theta),
        "theta_minus_one": str(theta - 1),
        "strict_high_frequency_summability": m * (2 - p) > 2,
        "H1_order_condition": m * lam >= 1,
        "strict_absorption_condition": theta > 1,
    }


n, m, p = sp.symbols("n m p", positive=True)
frequency_scale = m + n / p
lam = (1 + n / p - n / 2) / frequency_scale
theta = (2 * m - 2 + n) / (m * p + n)
margin = m * (2 - p) - 2

high_power = 1 - p / 2 + (1 - m * (1 - p / 2)) / frequency_scale
assert sp.simplify(high_power - lam) == 0
assert sp.simplify(2 * (1 - lam) / p - theta) == 0
assert sp.simplify(theta - 1 - margin / (m * p + n)) == 0
assert sp.simplify(m * lam - 1 - n * margin / (2 * (m * p + n))) == 0
power_of_y = 2 * lam + 2 * (1 - lam) * (1 - 1 / p)
assert sp.simplify(power_of_y - (2 - theta)) == 0
assert sp.simplify(power_of_y + theta - 1) == 1

q = sp.symbols("q", positive=True)
eta = m / (m * q + n)
uniform_low_power = (n / q) / (m + n / q)
uniform_high_power = 1 - m / (m + n / q)
assert sp.simplify(uniform_low_power - n / (m * q + n)) == 0
assert sp.simplify(uniform_high_power - uniform_low_power) == 0
assert sp.simplify((q - 1) * eta + uniform_low_power - (1 - eta)) == 0
example_eta = eta.subs({n: 4, m: Q(5, 2), q: 2})
assert example_eta == sp.Rational(5, 18)
assert 1 - example_eta == sp.Rational(13, 18)

main = exponents(4, Q(5, 2), Q(8, 7))
assert main["lambda"] == "5/12"
assert main["theta"] == "49/48"
assert main["strict_high_frequency_summability"]
assert main["strict_absorption_condition"]

invalid = exponents(4, Q(5, 2), Q(5, 4))
assert not invalid["H1_order_condition"]
assert not invalid["strict_high_frequency_summability"]
assert not invalid["strict_absorption_condition"]

# The dyadic summation in the paper does not establish the critical case.
boundary = exponents(4, Q(3), Q(4, 3))
assert boundary["H1_order_condition"]
assert not boundary["strict_high_frequency_summability"]
assert boundary["theta"] == "1"

alpha = sp.symbols("alpha", positive=True)
alpha_choice = {m: 2 + alpha, p: 1 + alpha / 4}
assert sp.simplify(margin.subs(alpha_choice) - alpha * (2 - alpha) / 4) == 0
for value in [Q(1, 100), Q(1, 10), Q(1, 4), Q(1, 2), Q(3, 4), Q(99, 100)]:
    example = exponents(4, 2 + value, 1 + value / 4)
    assert example["strict_high_frequency_summability"]
    assert example["H1_order_condition"]
    assert example["strict_absorption_condition"]

# Unit-circle fourth moments in an orthonormal basis of Sym^2(R^2).
gram = sp.Matrix([[sp.Rational(3, 8), sp.Rational(1, 8), 0],
                  [sp.Rational(1, 8), sp.Rational(3, 8), 0],
                  [0, 0, sp.Rational(1, 4)]])
assert gram.eigenvals() == {sp.Rational(1, 2): 1, sp.Rational(1, 4): 2}
product_eigenvalues = sp.kronecker_product(gram, gram).eigenvals()
assert min(product_eigenvalues) == sp.Rational(1, 16)
assert max(product_eigenvalues) == sp.Rational(1, 4)

# Hölder and Hilbert-scale powers in the separate C^9 argument.
assert Q(1) + Q(1, 3) + Q(2, 3) == 2
assert Q(2, 3) + Q(1, 3) == 1

report = {
    "status": "EXACT_ARITHMETIC_CHECKS_PASSED",
    "analytic_proof_machine_verified": False,
    "arbitrary_dimension": {
        "lambda": str(lam),
        "theta": str(theta),
        "theta_minus_one": "(m*(2-p)-2)/(mp+n)",
        "strict_absorption_condition": "m*(2-p) > 2",
        "defect_absorption_power_of_y": 1,
        "uniform_norm_defect_power": str(eta),
        "uniform_norm_input_power": str(1 - eta),
    },
    "main_parameters": main,
    "uniform_norm_example": {
        "n": 4, "m": "5/2", "q": 2,
        "input_power": str(1 - example_eta), "defect_power": str(example_eta),
    },
    "invalid_scaling_only_choice": invalid,
    "critical_case_outside_the_dyadic_proof": boundary,
    "general_alpha_choice": {
        "p": str(alpha_choice[p]),
        "strict_summability_margin": "alpha*(2-alpha)/4",
        "range": "0 < alpha < 1",
    },
    "circle_gram_eigenvalues": {str(k): v for k, v in gram.eigenvals().items()},
    "product_gram_eigenvalues": {str(k): v for k, v in product_eigenvalues.items()},
}
output = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
Path(__file__).with_name("audit_results.json").write_text(output, encoding="utf-8", newline="\n")
print(output, end="")
