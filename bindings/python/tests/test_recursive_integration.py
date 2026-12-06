"""Mixed differential towers through the Python/C binding."""

import math

import rssn


def _check_primitive(
    session: rssn.Session,
    source: str,
    points: tuple[float, ...] = (0.37, 0.91, 1.63),
) -> str:
    x = session.sym("x")
    integrand = session.parse(source)
    answer = session.compute(session.call("integral", integrand, x))
    assert answer.reduced, answer.text
    derivative = session.compute(session.call("diff", answer.term, x)).term
    for point in points:
        expected = integrand.eval(x=point)
        actual = derivative.eval(x=point)
        assert math.isclose(actual, expected, rel_tol=1e-6, abs_tol=1e-8)
    return answer.text


def test_recursive_tower_integration_through_the_binding() -> None:
    session = rssn.Session()
    _check_primitive(session, "x*exp(atan(x))/(1+x^2)^(3/2)")
    for scale, order in ((1, 1), (2, 1), (1, 2)):
        exponential = f"exp({scale}*x^2)"
        base = f"(1+{exponential})"
        chart = f"(sqrt({base})+ln({base}))"
        rate = f"{scale}*x*{exponential}/sqrt({base})+2*{scale}*x*{exponential}/{base}"
        source = f"-{order}*({rate})/{chart}^{order+1}"
        _check_primitive(session, source)


def test_recursive_tower_splits_algebraic_constants_and_a_special_residual() -> None:
    session = rssn.Session()
    _check_primitive(session, "(1/x+1/(2*sqrt(x+2)))/((ln(x)+sqrt(x+2))^2-sqrt(2))")
    base = "(1+exp(x^2))"
    chart = f"(sqrt({base})+ln({base}))"
    rate = f"x*exp(x^2)/sqrt({base})+2*x*exp(x^2)/{base}"
    answer = _check_primitive(session, f"-({rate})/{chart}^2+exp(x)/x")
    assert "ei(" in answer.lower()


def test_relative_kummer_divisor_through_the_binding() -> None:
    session = rssn.Session()
    root = "sqrt(ln(x)^3+x*ln(x)+1)"
    rate = f"(3*ln(x)^2/x+ln(x)+1)/(2*{root})"
    source = f"({rate})/({root}-1)+sqrt(2)*({rate})/({root}-2)"
    _check_primitive(session, source, (1.4, 1.9, 2.8))
