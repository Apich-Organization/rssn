use num_rational::BigRational;

use crate::api::Config;
use crate::api::Session;
use crate::api::diff;
use crate::graph::Cx;
use crate::graph::Engine;
use crate::graph::Env;
use crate::graph::Graph;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field::Frac;
use super::chart::Reciprocal;
use super::field::Element;
use super::field::Extension;
use super::logarithms::LogSearch;
use super::logarithms::find_logarithm;
use super::radical::RadicalBasis;
use super::reduction::Budget;
use super::reduction::Exactness;
use super::reduction::Stop;
use super::reduction::exact_primitive;
use super::syntax::TragerDecision;
use super::syntax::analyze;

fn q(integer: i64) -> BigRational {
    BigRational::from_integer(integer.into())
}

fn polynomial(coefficients: &[i64]) -> QPoly {
    coefficients.iter().copied().map(q).collect()
}

fn radical(
    radicand: &[i64],
    rank: usize,
) -> (Extension, RadicalBasis) {
    let mut defining = vec![Vec::new(); rank + 1];
    defining[0] = radicand.iter().copied().map(|n| q(-n)).collect();
    defining[rank] = vec![q(1)];
    (
        Extension::new(defining).unwrap(),
        RadicalBasis::new(polynomial(radicand), rank).unwrap(),
    )
}

#[test]
fn exact_primitive_in_non_radical_cubic() {
    // Y^3 + xY + 1 = 0. Check implicit differentiation and a genuine
    // finite-pole/infinity primitive in its full power basis.
    let extension = Extension::new(vec![
        polynomial(&[1]),
        polynomial(&[0, 1]),
        Vec::new(),
        polynomial(&[1]),
    ])
    .unwrap();
    let y = extension.generator();
    let x = extension.scalar(Frac::polynomial(&polynomial(&[0, 1])));
    let one = extension.scalar(Frac::constant(q(1)));
    let y_derivative = extension.derivative(&y).unwrap();
    let separant = extension
        .add(
            &x,
            &extension
                .scale(&extension.pow(&y, 2).unwrap(), &Frac::constant(q(3)))
                .unwrap(),
        )
        .unwrap();
    let identity = extension
        .add(&extension.mul(&separant, &y_derivative).unwrap(), &y)
        .unwrap();
    assert!(identity.is_zero());

    let numerator = extension.add(&y, &x).unwrap();
    let reciprocal = extension
        .inverse(&extension.sub(&y, &one).unwrap())
        .unwrap();
    let primitive = extension.mul(&numerator, &reciprocal).unwrap();
    let f = extension.derivative(&primitive).unwrap();
    let status = exact_primitive(&extension, &f, Budget::default()).unwrap();
    let Exactness::Exact(result) = status else {
        panic!("expected a primitive")
    };
    assert_eq!(extension.derivative(&result).unwrap(), f);
    assert_eq!(
        exact_primitive(
            &extension,
            &f,
            Budget {
                columns: 0,
                entries: 0
            }
        ),
        Err(Stop::Budget)
    );
}

#[test]
fn ramified_and_unramified_repeated_poles_reduce_together() {
    let (extension, basis) = radical(&[0, 1], 3);
    let y_component = extension
        .scale(
            &extension.generator(),
            &Frac::new(&polynomial(&[1]), &polynomial(&[0, 1])).unwrap(),
        )
        .unwrap();
    let scalar = extension.scalar(Frac::new(&polynomial(&[1]), &polynomial(&[-1, 1])).unwrap());
    let primitive = extension.add(&y_component, &scalar).unwrap();
    let f = extension.derivative(&primitive).unwrap();
    let result = basis.reduce(&extension, &f, 16).unwrap();
    assert!(result.remainder.is_zero());
    assert_eq!(extension.derivative(&result.exact).unwrap(), f);
}

#[test]
fn integral_basis_solves_constant_and_high_degree_coordinates() {
    let (extension, basis) = radical(&[1, 0, 0, 1], 3);
    let y = extension.generator();
    let high = extension
        .scale(&y, &Frac::polynomial(&polynomial(&[1, 0, 0, 0, 0, 7])))
        .unwrap();
    let constant_coordinate = extension.pow(&y, 2).unwrap();
    let primitive = extension.add(&high, &constant_coordinate).unwrap();
    let differential = extension.derivative(&primitive).unwrap();
    let reduced = basis.reduce(&extension, &differential, 16).unwrap();
    assert!(reduced.exact.is_zero());
    assert_eq!(
        basis
            .integrate_reduced(&extension, &reduced.remainder, 32)
            .unwrap(),
        Exactness::Exact(primitive)
    );
}

#[test]
fn logarithmic_divisor_of_order_three_on_positive_genus_curve() {
    let (extension, basis) = radical(&[1, 0, 0, -1], 2);
    let f = extension
        .scale(
            &extension.generator(),
            &Frac::new(&polynomial(&[1]), &polynomial(&[0, 1, 0, 0, -1])).unwrap(),
        )
        .unwrap();
    let reduced = basis.reduce(&extension, &f, 16).unwrap();
    assert_eq!(
        exact_primitive(&extension, &reduced.remainder, Budget::default()),
        Ok(Exactness::NotExact)
    );
    let LogSearch::Found(coefficient, argument) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected a logarithm")
    };
    assert_eq!(coefficient, BigRational::new(1.into(), 3.into()));
    let slope = extension
        .mul(
            &extension.derivative(&argument).unwrap(),
            &extension.inverse(&argument).unwrap(),
        )
        .unwrap();
    assert_eq!(
        extension
            .scale(&slope, &Frac::constant(coefficient))
            .unwrap(),
        f
    );
}

#[test]
fn nonzero_holomorphic_differential_has_no_in_field_primitive() {
    let (extension, basis) = radical(&[1, -1, 0, 1], 2);
    let inverse = extension.inverse(&extension.generator()).unwrap();
    let reduced = basis.reduce(&extension, &inverse, 16).unwrap();
    assert_eq!(reduced.exact, Element::default());
    assert_eq!(
        exact_primitive(&extension, &inverse, Budget::default()),
        Ok(Exactness::NotExact)
    );
    assert_eq!(
        find_logarithm(&extension, &basis, &reduced, Budget::default()),
        Some(LogSearch::NoResidues)
    );
}

#[test]
fn incompatible_good_reductions_certify_infinite_order() {
    let (extension, basis) = radical(&[-2, 0, 0, 1], 2);
    let denominator = polynomial(&[6, -2, 0, -3, 1]);
    let coefficient = Frac::new(&polynomial(&[5]), &denominator).unwrap();
    let f = extension
        .scale(&extension.generator(), &coefficient)
        .unwrap();
    let reduced = basis.reduce(&extension, &f, 16).unwrap();
    let LogSearch::InfiniteOrder([left, right]) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected incompatible finite orders")
    };
    assert_eq!((left.prime, left.order), (11, 6));
    assert_eq!((right.prime, right.order), (13, 19));
}

#[test]
fn reciprocal_chart_finds_a_logarithm_with_residues_at_infinity() {
    let (extension, basis) = radical(&[1, 0, 0, 0, 0, 0, 0, 0, 1], 2);
    let numerator = extension.scalar(Frac::polynomial(&polynomial(&[0, 0, 0, 1])));
    let inverse = extension.inverse(&extension.generator()).unwrap();
    let f = extension.mul(&numerator, &inverse).unwrap();
    let chart = Reciprocal::new(&extension, basis.radicand(), &f).unwrap();
    let pulled = chart.pull(&extension, &f).unwrap();
    let reduced = basis.reduce(&extension, &pulled, 16).unwrap();
    let LogSearch::Found(coefficient, argument) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected a logarithm on the reciprocal chart")
    };
    let old_argument = chart.push(&extension, &argument).unwrap();
    let slope = extension
        .mul(
            &extension.derivative(&old_argument).unwrap(),
            &extension.inverse(&old_argument).unwrap(),
        )
        .unwrap();
    assert_eq!(
        extension
            .scale(&slope, &Frac::constant(coefficient))
            .unwrap(),
        f
    );
}

#[test]
fn graph_route_integrates_an_inverse_sum_in_a_cubic_extension() {
    let session = Session::new();
    let source = "-(1+2*x/(3*(1+x^2)^(2/3)))/(x+(1+x^2)^(1/3))^2";
    let f = session.parse(source).unwrap();
    let requested = session.parse(&format!("integral({source}, x)")).unwrap();
    let answer = session.compute(requested, &Config::new()).unwrap();
    assert!(answer.reduced, "{}", answer.term);
    let derivative = session
        .compute(diff(answer.term, session.sym("x")), &Config::new())
        .unwrap();
    for point in [0.2, 0.8, 1.7] {
        let binding = [("x", point)];
        let expected = f.eval(&binding).unwrap();
        let actual = derivative.term.eval(&binding).unwrap();
        assert!(
            (actual - expected).abs() < 1e-8,
            "at {point}: {actual} instead of {expected}"
        );
    }
}

#[test]
fn inverse_of_a_conjugate_does_not_create_a_real_pole() {
    let session = Session::new();
    let y = "(x^3+x-1)^(1/3)";
    let source = format!("-((2*{y}+x)*(3*x^2+1)/(3*({y})^2)+{y}+2*x)/(({y})^2+x*{y}+x^2)^2");
    let request = session.parse(&format!("integral({source}, x)")).unwrap();
    let answer = session.compute(request, &Config::new()).unwrap();
    assert!(answer.reduced, "{}", answer.term);
    // At x=1 the real root Y=1 keeps Y^2+xY+x^2 nonzero, but the
    // other roots Y=exp(±2πi/3) both make it vanish. A coordinate
    // denominator obtained from the norm must not survive in the result.
    assert!(
        answer.term.eval(&[("x", 1.0)]).is_some_and(f64::is_finite),
        "{}",
        answer.term
    );
}

#[test]
fn analysis_preserves_a_checked_partial_when_the_residues_are_unsupported() {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &crate::rules::standard()).unwrap();
    let x = graph.sym("x");
    let f = graph.parse("-1/x^2+1/((x^2+2)*sqrt(x^3-x+1))").unwrap();
    let mut cx = Cx {
        graph: &mut graph,
        env: &Env::symbolic(),
        engine: &engine,
    };
    let Some(TragerDecision::Partial { primitive, residual }) = analyze(&mut cx, f, x) else {
        panic!("expected a checked Hermite reduction");
    };
    let derivative = super::super::derivative(cx.graph, primitive, x).unwrap();
    let mut env = Env::numeric(1e-12);
    env.bind(cx.graph.as_symbol(x).unwrap(), 2.0);
    let expected = cx.graph.eval(f, &env).unwrap();
    let actual = cx.graph.eval(derivative, &env).unwrap() + cx.graph.eval(residual, &env).unwrap();
    assert!((actual - expected).abs() < 1e-12);
}

#[test]
fn analysis_replays_positive_genus_obstructions() {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &crate::rules::standard()).unwrap();
    let x = graph.sym("x");
    let f = graph.parse("5/((x-3)*sqrt(x^3-2))").unwrap();
    let mut cx = Cx {
        graph: &mut graph,
        env: &Env::symbolic(),
        engine: &engine,
    };
    let first = analyze(&mut cx, f, x).unwrap();
    let TragerDecision::ProvenObstruction(certificate) = &first else {
        panic!("expected a torsion obstruction");
    };
    assert_eq!(certificate.variable, x);
    assert_eq!(certificate.degree, 2);
    assert_eq!(analyze(&mut cx, f, x), Some(first));
}

#[test]
fn rational_residue_values_over_a_nonlinear_closed_fiber() {
    // At H=1, the cubic x³+x+1 has no rational root, but every point
    // in the fiber has Y=±1. The residue values are therefore rational.
    // d log((Y−1)/(Y+1)) = H' dx/(Y*(H−1)).
    let (extension, basis) = radical(&[2, 1, 0, 1], 2);
    let p = polynomial(&[1, 1, 0, 1]);
    let denominator = crate::rules::poly::univariate::mul(&p, basis.radicand());
    let numerator = polynomial(&[1, 0, 3]);
    let integrand = extension
        .scale(
            &extension.generator(),
            &Frac::new(&numerator, &denominator).unwrap(),
        )
        .unwrap();
    let reduced = basis.reduce(&extension, &integrand, 16).unwrap();
    let LogSearch::Found(coefficient, argument) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected a logarithm with poles over the nonlinear fiber");
    };
    let slope = extension
        .mul(
            &extension.derivative(&argument).unwrap(),
            &extension.inverse(&argument).unwrap(),
        )
        .unwrap();
    assert_eq!(
        extension
            .scale(&slope, &Frac::constant(coefficient))
            .unwrap(),
        integrand
    );
}

#[test]
fn nonrational_residue_values_over_a_nonlinear_fiber_remain_unknown() {
    let (extension, basis) = radical(&[2, 1, 0, 1], 2);
    let p = polynomial(&[1, 1, 0, 1]);
    let denominator = crate::rules::poly::univariate::mul(&p, basis.radicand());
    let numerator = polynomial(&[0, 1, 0, 3]);
    let integrand = extension
        .scale(
            &extension.generator(),
            &Frac::new(&numerator, &denominator).unwrap(),
        )
        .unwrap();
    let reduced = basis.reduce(&extension, &integrand, 16).unwrap();
    assert_eq!(
        find_logarithm(&extension, &basis, &reduced, Budget::default()),
        None
    );
}

#[test]
fn closed_fiber_partition_keeps_zero_residue_components() {
    // H−1=(x²+1)(x²+2), and the rational multiplier overlaps only the
    // first factor. On that block the Y=±1 residues are 2 and 0.
    let (extension, basis) = radical(&[3, 0, 3, 0, 1], 2);
    let one = extension.scalar(Frac::constant(q(1)));
    let y = extension.generator();
    let y_minus_one = extension.sub(&y, &one).unwrap();
    let inverse = extension
        .inverse(&extension.add(&y, &one).unwrap())
        .unwrap();
    let ratio = extension.mul(&y_minus_one, &inverse).unwrap();
    let multiplier = Frac::new(&polynomial(&[1, 0, 1]), &polynomial(&[1, 1, 1])).unwrap();
    let argument = extension.scale(&ratio, &multiplier).unwrap();
    let inverse = extension.inverse(&argument).unwrap();
    let integrand = extension
        .mul(&extension.derivative(&argument).unwrap(), &inverse)
        .unwrap();
    let reduced = basis.reduce(&extension, &integrand, 16).unwrap();
    let LogSearch::Found(coefficient, found) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected a logarithm across the coprime support blocks");
    };
    let slope = extension
        .mul(
            &extension.derivative(&found).unwrap(),
            &extension.inverse(&found).unwrap(),
        )
        .unwrap();
    assert_eq!(
        extension
            .scale(&slope, &Frac::constant(coefficient))
            .unwrap(),
        integrand
    );
}

#[test]
fn good_reductions_bound_a_genus_two_residue_divisor() {
    // At x=0 on y²=1+x+x^5 the two residues are ±1. The first
    // good reductions have Jacobian orders 36 (p=5) and 88 (p=11).
    let h = [1, 1, 0, 0, 0, 1];
    let (extension, basis) = radical(&h, 2);
    let at_zero = polynomial(&[0, 1]);
    let denominator = crate::rules::poly::univariate::mul(&at_zero, basis.radicand());
    let f = extension
        .scale(
            &extension.generator(),
            &Frac::new(&polynomial(&[1]), &denominator).unwrap(),
        )
        .unwrap();
    let reduced = basis.reduce(&extension, &f, 16).unwrap();
    let LogSearch::NonprincipalAfterGoodReduction(bound) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected an exact obstruction after a bounded principal-divisor test");
    };
    assert_eq!(*bound.multiplier(), num_bigint::BigUint::from(4_u64));
    let model = super::jacobian::HyperellipticModel::rational(&polynomial(&h)).unwrap();
    assert!(
        bound
            .check(&model, &mut super::jacobian::Budget::new(65_536))
            .unwrap()
    );
}

#[test]
fn nonsplit_residue_support_descends_as_a_divisor_over_q() {
    // At x²+1=0 both signs of Y are rational over the base residue field.
    // The full residue divisor descends to Q although its points do not.
    let h = [-1, -4, -2, -3, 0, 1];
    let (extension, basis) = radical(&h, 2);
    let at_complex = polynomial(&[1, 0, 1]);
    let denominator = crate::rules::poly::univariate::mul(&at_complex, basis.radicand());
    let f = extension
        .scale(
            &extension.generator(),
            &Frac::new(&polynomial(&[0, 2]), &denominator).unwrap(),
        )
        .unwrap();
    let reduced = basis.reduce(&extension, &f, 16).unwrap();
    let LogSearch::NonprincipalAfterGoodReduction(bound) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected an exact obstruction at the nonsplit support");
    };
    assert_eq!(*bound.multiplier(), num_bigint::BigUint::from(1_u64));
}

#[test]
fn the_rank_one_divisor_includes_finite_and_infinite_ramified_places() {
    // At x=0 and infinity, x has orders 2 and -2. The remaining
    // residues come from dlog((y-1)/(y+1)) at H=1.
    let (extension, basis) = radical(&[0, 1, 0, 0, 0, 1], 2);
    let y = extension.generator();
    let x = polynomial(&[0, 1]);
    let one = extension.scalar(Frac::constant(q(1)));
    let factor = extension
        .mul(
            &extension.sub(&y, &one).unwrap(),
            &extension
                .inverse(&extension.add(&y, &one).unwrap())
                .unwrap(),
        )
        .unwrap();
    let argument = extension.scale(&factor, &Frac::polynomial(&x)).unwrap();
    let integrand = extension
        .mul(
            &extension.derivative(&argument).unwrap(),
            &extension.inverse(&argument).unwrap(),
        )
        .unwrap();
    let reduced = basis.reduce(&extension, &integrand, 16).unwrap();
    let LogSearch::Found(weight, witness) =
        super::hyperelliptic::find_logarithm(&extension, &basis, &reduced, Budget::default())
            .unwrap()
    else {
        panic!("expected a divisor meeting both charts");
    };
    let derivative = extension
        .mul(
            &extension.derivative(&witness).unwrap(),
            &extension.inverse(&witness).unwrap(),
        )
        .unwrap();
    assert_eq!(
        extension
            .scale(&derivative, &Frac::constant(weight))
            .unwrap(),
        integrand
    );
}

#[test]
fn ramified_infinity_does_not_hide_a_nonprincipal_residue_divisor() {
    let (extension, basis) = radical(&[1, 1, 0, 0, 0, 1], 2);
    let denominator = polynomial(&[0, 1]);
    let even = Frac::new(&polynomial(&[1]), &denominator).unwrap();
    let odd = Frac::new(
        &polynomial(&[1]),
        &crate::rules::poly::univariate::mul(&denominator, basis.radicand()),
    )
    .unwrap();
    let f = extension.element(vec![even, odd]).unwrap();
    let reduced = basis.reduce(&extension, &f, 16).unwrap();
    let LogSearch::NonprincipalHyperelliptic(proof) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected an exact obstruction with ramified infinity");
    };
    assert_eq!(*proof.bound.multiplier(), num_bigint::BigUint::from(4_u64));
}

#[test]
fn quadratic_constant_residues_construct_both_logarithmic_directions() {
    // At x=0 on y²=x³+2 the residues are 1±1/sqrt(2),
    // together with the rational residue at infinity.
    let (extension, basis) = radical(&[2, 0, 0, 1], 2);
    let x = polynomial(&[0, 1]);
    let denominator = crate::rules::poly::univariate::mul(&x, basis.radicand());
    let f = extension
        .element(vec![
            Frac::new(&polynomial(&[1]), &x).unwrap(),
            Frac::new(&polynomial(&[1]), &denominator).unwrap(),
        ])
        .unwrap();
    let reduced = basis.reduce(&extension, &f, 16).unwrap();
    let LogSearch::NumberFieldFound(logarithms) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected both directions");
    };
    assert_eq!(logarithms.len(), 2);
    let slope = logarithms
        .iter()
        .fold(Element::default(), |sum, logarithm| {
            extension
                .add(&sum, &logarithm.slope(&extension).unwrap())
                .unwrap()
        });
    assert_eq!(slope, f);
}

#[test]
fn real_quadratic_constant_divisors_prove_an_exact_obstruction() {
    let (extension, basis) = radical(&[2, 1, 0, 0, 0, 1], 2);
    let x = polynomial(&[0, 1]);
    let denominator = crate::rules::poly::univariate::mul(&x, basis.radicand());
    let f = extension
        .scale(
            &extension.generator(),
            &Frac::new(&polynomial(&[1]), &denominator).unwrap(),
        )
        .unwrap();
    let reduced = basis.reduce(&extension, &f, 16).unwrap();
    assert!(matches!(
        find_logarithm(&extension, &basis, &reduced, Budget::default()),
        Some(LogSearch::QuadraticNonprincipal(_))
    ));
}

#[test]
fn cubic_kummer_divisors_use_normalized_good_reduction() {
    let (extension, basis) = radical(&[1, 1, 1], 3);
    let coefficient = Frac::new(&polynomial(&[1]), &polynomial(&[0, 1, 1])).unwrap();
    let integrand = extension
        .element(vec![Frac::zero(), coefficient.clone(), coefficient])
        .unwrap();
    let reduced = basis.reduce(&extension, &integrand, 16).unwrap();
    let LogSearch::NonprincipalAfterGoodReduction(bound) =
        find_logarithm(&extension, &basis, &reduced, Budget::default()).unwrap()
    else {
        panic!("expected exact nonprincipality in a cubic cover");
    };
    assert_eq!(*bound.multiplier(), num_bigint::BigUint::from(6_u64));
}

#[test]
fn the_infinity_inertia_test_does_not_discard_an_invariant_residue() {
    // At infinity Y has inertia-trivial weight for n=deg(H)=3.
    // The form Y*dx/(x²+1) has a nonzero residue in the infinity fiber.
    let (_, basis) = radical(&[1, 1, 0, 1], 3);
    let coefficient = Frac::new(&polynomial(&[1]), &polynomial(&[1, 0, 1])).unwrap();
    assert!(super::logarithms::residue_denominator(&basis, &coefficient, 1).is_none());
}

#[test]
fn conic_charts_integrate_without_a_rational_base_point() {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &crate::rules::standard()).unwrap();
    let x = graph.sym("x");
    let symbol = graph.as_symbol(x).unwrap();
    let mut cx = Cx {
        graph: &mut graph,
        env: &Env::symbolic(),
        engine: &engine,
    };
    for source in [
        // The odd residual at infinity and a rational pole.
        "(2*x+1)/((x-2)*sqrt(2*x^2+3))",
        // Shifted conjugate poles, with nonzero real and imaginary parts.
        "(3*x-2)/((x^2+2*x+3)*sqrt(2*x^2+3))",
        // Both exceptional square-root orientations at conjugate poles.
        "1/((x^2+1)*sqrt(2*x^2+3))",
        "x/((x^2+4)*sqrt(2*x^2+3))",
        // Opposite signs of D at the two real quadratic embeddings.
        "(1+x)/((x^2-2)*sqrt(3+2*x-x^2))",
        // Repeated and ramified poles are removed before the charts.
        "(1+x)/((x^2+1)^2*sqrt(2*x^2+3)^3)",
        "(x+sqrt(2*x^2+3))/(1+x^2)",
    ] {
        let input = cx.graph.parse(source).unwrap();
        let Some(TragerDecision::Solved {
            primitive,
            elementary: true,
        }) = analyze(&mut cx, input, x)
        else {
            panic!("expected an elementary primitive for {source}");
        };
        let derivative = super::super::derivative(cx.graph, primitive, x).unwrap();
        for point in [-0.5, 0.3, 0.8] {
            let mut env = Env::numeric(1e-12);
            env.bind(symbol, point);
            let want = cx.graph.eval(input, &env).unwrap();
            let got = cx.graph.eval(derivative, &env).unwrap();
            assert!(
                (want - got).abs() < 1e-8 * (1.0 + want.abs()),
                "{source}: {got} vs {want}"
            );
        }
    }
}

#[test]
fn positive_conic_primitive_stays_finite_on_both_tails() {
    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &crate::rules::standard()).unwrap();
    let x = graph.sym("x");
    let symbol = graph.as_symbol(x).unwrap();
    let mut cx = Cx {
        graph: &mut graph,
        env: &Env::symbolic(),
        engine: &engine,
    };
    let input = cx.graph.parse("1/sqrt(x^2+2*x+4)").unwrap();
    let Some(TragerDecision::Solved { primitive, .. }) = analyze(&mut cx, input, x) else {
        panic!("expected an elementary primitive");
    };
    let mut env = Env::numeric(0.0);
    env.bind(symbol, -1.0);
    let at_center = cx.graph.eval(primitive, &env).unwrap();
    for offset in [-1.0e12_f64, 1.0e12] {
        env.bind(symbol, offset - 1.0);
        let difference = cx.graph.eval(primitive, &env).unwrap() - at_center;
        let expected = (offset / 3.0_f64.sqrt()).asinh();
        assert!(
            (difference - expected).abs() < 1e-12,
            "{difference} vs {expected}"
        );
    }
}
