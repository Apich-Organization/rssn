use crate::graph::Cx;
use crate::graph::Engine;
use crate::graph::Env;
use crate::graph::Graph;
use crate::rules::calculus;

use super::super::Functions;
use super::super::tower::Kind;
use super::Coeff;
use super::Elem;
use super::Extension;
use super::Q;
use super::Tower;
use super::integrate;

fn integer(value: i64) -> Elem {
    Elem::from_q(&Q::from_integer(value.into()))
}

fn logarithmic_tower() -> Tower {
    let mut tower = Tower::with_variable();
    tower.push(Kind::Log, Elem::zero(), Elem::gen_at(1).inv().unwrap());
    tower
}

#[test]
fn separable_nonbinomial_relation_over_a_logarithmic_tower() {
    let tower = logarithmic_tower();
    let x = Elem::gen_at(1);
    let t = Elem::gen_at(2);
    // P(Y) = Y³ + tY + x. Both independent coefficient derivatives are
    // present in the constraint (3Y²+t) DY + Y/x + 1 = 0.
    let extension = Extension::new(
        &tower,
        vec![x.clone(), t.clone(), Elem::zero(), Elem::one()],
    )
    .unwrap();
    let y = extension.generator();
    let y_squared = extension.power(&y, 2).unwrap();
    let separant = extension.add(
        &extension
            .mul(&extension.scalar(integer(3)), &y_squared)
            .unwrap(),
        &extension.scalar(t),
    );
    let coefficient = extension
        .mul(&extension.scalar(x.inv().unwrap()), &y)
        .unwrap();
    let term = extension
        .mul(&separant, &extension.derivative(&y).unwrap())
        .unwrap();
    let constraint = extension.add(
        &extension.add(&term, &coefficient),
        &extension.scalar(Elem::one()),
    );
    assert!(constraint.is_zero());

    let argument = extension.add(&y, &extension.scalar(integer(1)));
    let inverse = extension.inverse(&argument).unwrap();
    let identity = extension.mul(&inverse, &argument).unwrap();
    assert!(
        extension
            .sub(&identity, &extension.scalar(Elem::one()))
            .is_zero()
    );
    let product_derivative = extension.add(
        &extension
            .mul(&extension.derivative(&inverse).unwrap(), &argument)
            .unwrap(),
        &extension
            .mul(&inverse, &extension.derivative(&argument).unwrap())
            .unwrap(),
    );
    assert!(product_derivative.is_zero());
}

#[test]
fn extension_distinguishes_nonunits_from_inseparable_presentations() {
    let tower = logarithmic_tower();
    let t = Elem::gen_at(2);
    let square = t.mul(&t);
    // Squarefree but split: Y−t is nonzero and not a unit.
    let extension = Extension::new(&tower, vec![square.neg(), Elem::zero(), Elem::one()]).unwrap();
    let factor = extension.sub(&extension.generator(), &extension.scalar(t.clone()));
    assert!(!factor.is_zero());
    assert!(extension.inverse(&factor).is_none());
    // A repeated factor has a nonunit separant.
    assert!(Extension::new(&tower, vec![square, integer(-2).mul(&t), Elem::one()]).is_none());
}

#[test]
fn kummer_layer_solves_inverse_sums_over_transcendental_coefficients() {
    let tower = logarithmic_tower();
    let t = Elem::gen_at(2);
    let h = t.pow_i(3).unwrap().add(&t).add(&integer(2));
    let extension = Extension::new(
        &tower,
        vec![h.neg(), Elem::zero(), Elem::zero(), Elem::one()],
    )
    .unwrap();
    let denominator = extension.add(&extension.generator(), &extension.scalar(t));
    let primitive = extension.inverse(&denominator).unwrap();
    let input = extension.derivative(&primitive).unwrap();
    let solution = extension.primitive(&input).unwrap();
    assert!(
        extension
            .sub(&extension.derivative(&solution).unwrap(), &input)
            .is_zero()
    );
}

#[test]
fn symbolic_bridge_uses_the_original_denominators() {
    for (source, branch) in [
        ("-1/(2*x*sqrt(ln(x)+2)*(1+sqrt(ln(x)+2))^2)", "ln(x)"),
        ("-exp(x)/(2*sqrt(exp(x)+2)*(1+sqrt(exp(x)+2))^2)", "exp(x)"),
    ] {
        let mut graph = Graph::new();
        let engine = Engine::install(&mut graph, &[calculus()]).unwrap();
        let input = graph.parse(source).unwrap();
        let x = graph.sym("x");
        let integral = graph.ops().lookup("integral").unwrap();
        let functions = *graph.ops().attr::<Functions>(integral).unwrap();
        let env = Env::symbolic();
        let mut cx = Cx {
            graph: &mut graph,
            env: &env,
            engine: &engine,
        };
        let primitive = integrate(&mut cx, functions, input, x)
            .unwrap_or_else(|| panic!("expected a primitive over {branch}"));
        let derivative = calculus::derivative(cx.graph, primitive, x).unwrap();
        let symbol = cx.graph.as_symbol(x).unwrap();
        for point in [0.6, 1.2, 2.8] {
            let mut env = Env::numeric(1e-12);
            env.bind(symbol, point);
            let f = cx.graph.eval(input, &env).unwrap();
            let back = cx.graph.eval(derivative, &env).unwrap();
            assert!(
                (back - f).abs() < 1e-10,
                "{source}: {point} gives {back} instead of {f}"
            );
        }
    }
}

#[test]
fn a_nonbinomial_extension_uses_a_coupled_rational_connection() {
    let tower = Tower::with_variable();
    let x = Elem::gen_at(1);
    let one = Elem::one();
    let modulus = vec![x.pow_i(2).unwrap().add(&one), x.clone(), Elem::zero(), one];
    let extension = Extension::new(&tower, modulus).unwrap();
    let y = extension.generator();
    let known = extension.add(
        &extension.scalar(x),
        &extension.add(&y, &extension.mul(&y, &y).unwrap()),
    );
    let apply = |coefficient| {
        let derivative = extension.derivative(coefficient).unwrap();
        let product = extension.mul(&y, coefficient).unwrap();
        extension.add(&derivative, &product)
    };
    let input = apply(&known);
    let answer = extension.rational_connection(&y, &input).unwrap().unwrap();
    assert!(extension.sub(&apply(&answer), &input).is_zero());
}
