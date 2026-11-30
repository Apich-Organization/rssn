"""Check the public Rust certificates with SymPy's independent polynomial arithmetic.

With SymPy installed, run the following commands.

    cargo test --profile dev --test abelian_reduction -- --nocapture > abelian.log
    python tests/abelian_oracle.py abelian.log
"""

import re
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

import sympy as sp
from sympy.polys.matrices import DomainMatrix

z, t, y = sp.symbols("z t y")
names = {"z": z, "t": t, "y": y}


def expression(source):
    return sp.sympify(source.replace("^", "**"), locals=names)


def output(log, marker):
    match = re.search(rf"\b{marker} (.+)", log)
    if match is None:
        raise ValueError(f"test output is missing {marker}")
    return expression(match[1])


def check_certificate(integrand, primitive, remainder, curve):
    field = sp.QQ.frac_field(t)

    def poly(value):
        return sp.Poly(value, z, y, domain=field)

    derivative = (
        poly(sp.diff(primitive, z))
        + poly(y * sp.diff(primitive, t))
        + poly(sp.diff(curve, t) * sp.diff(primitive, y) / 2)
    )
    assert (poly(integrand) - derivative - poly(remainder)).rem(poly(y**2 - curve)).is_zero


def coefficient_ansatz(integrand, curve):
    """Find (A+B*y)/den in one exact linear system for this benchmark."""
    num, den = sp.cancel(integrand).as_numer_denom()
    assert den.free_symbols <= {t}
    rhs = sp.Poly(num * den, z, t, y)
    z_bound = int(rhs.degree(z)) + 1
    t_bound = int(sp.degree(num, t)) + 1
    potential = [
        (part, i, k)
        for part in range(2)
        for i in range(z_bound + 1)
        for k in range(t_bound + 1)
    ]
    row_ids = {}

    def row(key):
        return row_ids.setdefault(key, len(row_ids))

    den_terms = sp.Poly(den, t).terms()
    den_derivative = sp.diff(den, t)
    slope_derivative = sp.diff(curve, t) / 2
    polynomials = {}
    for k in range(t_bound + 1):
        power = t**k
        derivative = sp.diff(power, t) * den - power * den_derivative
        polynomials[0, k] = sp.Poly(derivative, t).terms()
        polynomials[1, k] = sp.Poly(curve * derivative + slope_derivative * power * den, t).terms()
    entries = {}
    for index, (part, i, k) in enumerate(potential):
        if i:
            for (power,), coefficient in den_terms:
                entries[row((i - 1, k + power, part)), index] = sp.QQ.from_sympy(i * coefficient)
        for (power,), coefficient in polynomials[part, k]:
            if coefficient:
                entries[row((i, power, 1 - part)), index] = sp.QQ.from_sympy(coefficient)
    # Fix the additive constant by zeroing an even numerator coefficient
    # where the denominator has a nonzero coefficient.
    (fixed_power,), _ = den_terms[-1]
    entries[row("constant"), potential.index((0, 0, fixed_power))] = sp.QQ.one
    constants = {(row(powers), 0): sp.QQ.from_sympy(value) for powers, value in rhs.terms()}
    matrix = DomainMatrix.from_dok(entries, (len(row_ids), len(potential)), sp.QQ)
    target = DomainMatrix.from_dok(constants, (len(row_ids), 1), sp.QQ)
    reduced, pivots = matrix.hstack(target).rref(method="GJ")
    assert pivots == tuple(range(len(potential)))
    solution = reduced.extract(range(len(potential)), [len(potential)])
    assert matrix * solution == target
    terms = []
    for (index, _), value in solution.to_dok().items():
        part, i, k = potential[index]
        terms.append(sp.QQ.to_sympy(value) * z**i * t**k * y**part)
    primitive = sp.Add(*terms) / den
    return primitive, matrix.shape


def main(path):
    log = Path(path).read_text(encoding="utf-8", errors="replace")
    paper = expression("((t^2-t-1)*y-4+(2*z+2)*t^4+(4*z+2)*t^3-4*z*t^2-4*t)/((t+1)*t^2)")
    check_certificate(paper, output(log, "PAPER_PRIMITIVE"), 0, 4 * (t**3 + 1))
    curve = (t**2 + 1) * (t**9 + t + 1)
    integrand = output(log, "GENUS_FIVE_INPUT")
    primitive = output(log, "GENUS_FIVE_PRIMITIVE")
    remainder = output(log, "GENUS_FIVE_OBSTRUCTION")
    check_certificate(integrand, primitive, 0, curve)
    obstruction = (z**2 - 3 * z) * t**8
    check_certificate(integrand + obstruction, primitive, remainder, curve)
    assert sp.expand(remainder - obstruction) == 0
    assert 2 * (sp.degree(remainder, t) + 1) > sp.degree(curve, t)
    genus_twenty = (t**2 + 1) * (t**39 + t + 1)
    big_integrand = output(log, "GENUS_TWENTY_INPUT")
    big_primitive = output(log, "GENUS_TWENTY_PRIMITIVE")
    big_remainder = output(log, "GENUS_TWENTY_OBSTRUCTION")
    big_obstruction = (z - 1) * t**38
    check_certificate(big_integrand, big_primitive, 0, genus_twenty)
    check_certificate(big_integrand + big_obstruction, big_primitive, big_remainder, genus_twenty)
    assert sp.expand(big_remainder - big_obstruction) == 0
    assert 2 * (sp.degree(big_remainder, t) + 1) > sp.degree(genus_twenty, t)
    print(f"SymPy {sp.__version__}: all five exact identities and both obstruction degrees verified.")
    if "--benchmark" in sys.argv[2:]:
        discovered, shape = coefficient_ansatz(integrand, curve)
        check_certificate(integrand, discovered, 0, curve)
        samples = []
        for _ in range(3):
            start = perf_counter()
            coefficient_ansatz(integrand, curve)
            samples.append((perf_counter() - start) * 1000)
        print(f"SymPy coefficient ansatz: {shape[0]} by {shape[1]} exact system, median {median(samples):.3f} ms.")


if __name__ == "__main__":
    main(sys.argv[1])
