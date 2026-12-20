use super::*;

fn integer(value: i64) -> Value {
    Value::from_q(&Q::from_integer(value.into()))
}

#[test]
fn inverse_maps_preserve_relations_and_derivatives_through_alternating_layers() {
    let constants =
        Field::number_field(&[-Q::from_integer(2.into()), Q::zero(), Q::one()]).unwrap();
    let constant = constants.generator().unwrap();
    let x_field = constants.variable().unwrap();
    let x = x_field.generator().unwrap();
    let exponentials = x_field.hyperexponential(constant.clone()).unwrap();
    let e = exponentials.generator().unwrap();
    let primitive_rate = e.quotient(&x).unwrap();
    let primitives = exponentials.primitive(primitive_rate.clone()).unwrap();
    let u = primitives.generator().unwrap();
    let algebraic = primitives
        .algebraic(vec![u.sum(&x).unwrap().neg(), Value::zero(), Value::one()])
        .unwrap();
    let y = algebraic.generator().unwrap();
    assert_eq!(y.power(2).unwrap(), u.sum(&x).unwrap());
    assert_eq!(
        integer(2)
            .product(&y)
            .unwrap()
            .product(&y.differential().unwrap())
            .unwrap(),
        primitive_rate.sum(&Value::one()).unwrap()
    );
    let images = vec![constant, x, e, u, y];
    let identity =
        DifferentialMap::new(algebraic.clone(), algebraic.clone(), images.clone()).unwrap();
    assert!(identity.mutually_inverse(&identity).unwrap());
    let mut incorrect = images;
    incorrect[4] = Value::zero();
    assert!(matches!(
        DifferentialMap::new(algebraic.clone(), algebraic, incorrect),
        Err(FieldError::InvalidRelation)
    ));
}

#[test]
fn a_number_field_embedding_and_a_conditional_specialization_are_distinct() {
    let number = Field::number_field(&[Q::one(), Q::zero(), Q::one()]).unwrap();
    let i = number.generator().unwrap();
    assert_eq!(i.power(2).unwrap(), integer(-1));
    let variable = number.variable().unwrap();
    let inclusion = DifferentialMap::new(number.clone(), variable, vec![i.clone()]).unwrap();
    assert!(inclusion.embeds_constant_field());
    assert_eq!(inclusion.apply(&i).unwrap(), i);
    let formal = Field::rationals().primitive(Value::zero()).unwrap();
    let t = formal.generator().unwrap();
    let specialization = DifferentialMap::new(formal, number, vec![Value::zero()]).unwrap();
    assert!(!specialization.embeds_constant_field());
    assert_eq!(specialization.apply(&t).unwrap(), Value::zero());
    assert_eq!(
        specialization.apply(&t.reciprocal().unwrap()),
        Err(FieldError::NonUnit)
    );
}

#[test]
fn transversely_constructed_presentations_are_not_coerced_by_depth() {
    let a = Field::rationals().variable().unwrap().generator().unwrap();
    let b = Field::rationals().variable().unwrap().generator().unwrap();
    assert_eq!(a.sum(&b), Err(FieldError::PresentationMismatch));
    assert!(!a.add(&b).is_zero());
}

#[test]
fn a_normal_pole_reduces_over_an_algebraic_coefficient_field() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let y_layer = x_field
        .algebraic(vec![
            x.sum(&integer(2)).unwrap().neg(),
            Value::zero(),
            Value::one(),
        ])
        .unwrap();
    let y = y_layer.generator().unwrap();
    let u_layer = y_layer.primitive(x.reciprocal().unwrap()).unwrap();
    let u = u_layer.generator().unwrap();
    let pole = u.difference(&y).unwrap();
    let primitive = pole.reciprocal().unwrap();
    let logarithm_rate = pole.differential().unwrap().quotient(&pole).unwrap();
    let source = primitive
        .differential()
        .unwrap()
        .sum(&logarithm_rate)
        .unwrap();
    let result = normal::reduce(&source).unwrap().unwrap();
    assert_eq!(result.exact, primitive);
    assert_eq!(result.remainder, logarithm_rate);
    assert_eq!(result.poles.len(), 1);
    assert_eq!(result.poles[0].residue, vec![Value::one()]);
    assert!(result.check(&source).unwrap());
}

#[test]
fn special_and_normal_exponential_places_remain_distinct_over_a_mixed_base() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let u_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
    let u = u_field.generator().unwrap();
    let e_field = u_field.hyperexponential(u).unwrap();
    let e = e_field.generator().unwrap();
    let singular = e.power(-2).unwrap();
    let primitive = e.sum(&Value::one()).unwrap().reciprocal().unwrap();
    let source = singular.sum(&primitive.differential().unwrap()).unwrap();
    let result = normal::reduce(&source).unwrap().unwrap();
    assert_eq!(result.exact, primitive);
    assert_eq!(result.remainder, singular);
    assert!(result.check(&source).unwrap());
}

#[test]
fn a_minimal_normal_residue_polynomial_distinguishes_a_variable_root() {
    use super::residues::ResiduePolynomial;
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let u_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
    let u = u_field.generator().unwrap();
    let one = Value::one();
    let first = u.sum(&one).unwrap();
    let second = u.sum(&integer(2)).unwrap();
    let l1 = first.differential().unwrap().quotient(&first).unwrap();
    let l2 = second.differential().unwrap().quotient(&second).unwrap();
    let source = l1.sum(&integer(2).product(&l2).unwrap()).unwrap();
    let result = normal::reduce(&source).unwrap().unwrap();
    let polynomial = ResiduePolynomial::derive(&result.poles[0]).unwrap();
    assert!(polynomial.constants_only().unwrap());
    assert!(polynomial.check(&result.poles[0]).unwrap());
    let (logs, replay) = residues::logarithms(&u_field, &result.poles[0])
        .unwrap()
        .unwrap();
    assert_eq!(logs.len(), 2);
    assert_eq!(source, replay);
    let variable_residue = l1.sum(&x.product(&l2).unwrap()).unwrap();
    let result = normal::reduce(&variable_residue).unwrap().unwrap();
    let variable_polynomial = ResiduePolynomial::derive(&result.poles[0]).unwrap();
    assert!(!variable_polynomial.constants_only().unwrap());
    assert!(!polynomial.check(&result.poles[0]).unwrap());
}

#[test]
fn recursive_system_keeps_primitive_coefficient_constants_until_the_last_row() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let reciprocal = x.reciprocal().unwrap();
    let u_field = x_field.primitive(reciprocal.clone()).unwrap();
    let u = u_field.generator().unwrap();
    let source = u.sum(&Value::one()).unwrap().sum(&reciprocal).unwrap();
    let result = system::integrate(&source, &x_field).unwrap().unwrap();
    assert_eq!(result.differential().unwrap(), source);
    assert_eq!(result, x.sum(&Value::one()).unwrap().product(&u).unwrap());
    let result = system::solve_span(
        &x_field,
        &Value::zero(),
        &source_for_span(&x),
        &[reciprocal],
    )
    .unwrap()
    .unwrap();
    assert_eq!(result[1], integer(-1));
    assert_eq!(result[0].differential().unwrap(), integer(2));
}

fn source_for_span(x: &Value) -> Value {
    integer(2).sum(&x.reciprocal().unwrap()).unwrap()
}

#[test]
fn a_single_connection_transports_through_three_alternating_layers() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let a_field = x_field
        .algebraic(vec![
            x.sum(&integer(2)).unwrap().neg(),
            Value::zero(),
            Value::one(),
        ])
        .unwrap();
    let a = a_field.generator().unwrap();
    let u_field = a_field.primitive(x.reciprocal().unwrap()).unwrap();
    let u = u_field.generator().unwrap();
    let e_field = u_field.hyperexponential(u).unwrap();
    let e = e_field.generator().unwrap();
    let primitive = a.product(&e).unwrap();
    let source = primitive.differential().unwrap();
    let integrated = system::integrate(&source, &x_field).unwrap().unwrap();
    assert_eq!(integrated.differential().unwrap(), source);
    assert_eq!(integrated, primitive);
}

#[test]
fn a_constant_embedding_lifts_each_relative_relation() {
    // K = Q(sqrt(2)), L = Q(sqrt(2)+sqrt(3)). The specified image
    // (a^3-9a)/2 is sqrt(2), so reaching L requires no numerical match.
    let source_constants =
        Field::number_field(&[-Q::from_integer(2.into()), Q::zero(), Q::one()]).unwrap();
    let source_constant = source_constants.generator().unwrap();
    let target_constants = Field::number_field(&[
        Q::one(),
        Q::zero(),
        -Q::from_integer(10.into()),
        Q::zero(),
        Q::one(),
    ])
    .unwrap();
    let a = target_constants.generator().unwrap();
    let image = a
        .power(3)
        .unwrap()
        .difference(&integer(9).product(&a).unwrap())
        .unwrap()
        .quotient(&integer(2))
        .unwrap();
    assert_eq!(image.power(2).unwrap(), integer(2));
    let x_field = source_constants.variable().unwrap();
    let x = x_field.generator().unwrap();
    let e_field = x_field.hyperexponential(source_constant).unwrap();
    let e = e_field.generator().unwrap();
    let y_field = e_field
        .algebraic(vec![x.sum(&e).unwrap().neg(), Value::zero(), Value::one()])
        .unwrap();
    let y = y_field.generator().unwrap();
    let u_field = y_field.primitive(y.reciprocal().unwrap()).unwrap();
    let u = u_field.generator().unwrap();
    let (target, map) = u_field
        .extend_constants(&target_constants, Some(image))
        .unwrap();
    assert_eq!(target.constant_field(), target_constants);
    let value = x.product(&u).unwrap().quotient(&y).unwrap();
    assert_eq!(
        map.apply(&value.differential().unwrap()).unwrap(),
        map.apply(&value).unwrap().differential().unwrap()
    );
}

#[test]
fn a_nonconstant_residue_replays_in_an_independently_constructed_admitted_tower() {
    fn input(change: bool) -> Value {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let e_field = x_field
            .hyperexponential(integer(2).product(&x).unwrap())
            .unwrap();
        let e = e_field.generator().unwrap();
        let r = e.sum(&Value::one()).unwrap();
        let y_field = e_field
            .algebraic(vec![r.neg(), Value::zero(), Value::one()])
            .unwrap();
        let y = y_field.generator().unwrap();
        let rate = r.differential().unwrap().quotient(&r).unwrap();
        let u_field = y_field.primitive(rate).unwrap();
        let pole = u_field.generator().unwrap().sum(&y).unwrap();
        let residue = if change { Value::one() } else { x };
        residue
            .product(&pole.differential().unwrap().quotient(&pole).unwrap())
            .unwrap()
    }
    let source = input(false);
    let proof = obstruction::NormalObstruction::prove(&source)
        .unwrap()
        .unwrap();
    assert!(proof.check(&input(false)).unwrap());
    assert!(!proof.check(&input(true)).unwrap());
    assert!(
        obstruction::NormalObstruction::prove(&input(true))
            .unwrap()
            .is_none()
    );
}

#[test]
fn formal_arithmetic_does_not_admit_a_dependent_primitive_or_exponential() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let primitive = x_field.primitive(Value::one()).unwrap();
    assert!(admission::Admission::prove(&primitive).unwrap().is_none());
    let exponential = x_field.hyperexponential(x.reciprocal().unwrap()).unwrap();
    assert!(admission::Admission::prove(&exponential).unwrap().is_none());
    let algebraic = x_field
        .algebraic(vec![x.power(2).unwrap().neg(), Value::zero(), Value::one()])
        .unwrap();
    assert!(admission::Admission::prove(&algebraic).unwrap().is_none());
}

#[test]
fn split_logarithms_transport_an_existing_nonrational_constant_field() {
    let constants =
        Field::number_field(&[-Q::from_integer(2.into()), Q::zero(), Q::one()]).unwrap();
    let c = constants.generator().unwrap();
    let x_field = constants.variable().unwrap();
    let x = x_field.generator().unwrap();
    let rate = x.reciprocal().unwrap();
    let u_field = x_field.primitive(rate.clone()).unwrap();
    let u = u_field.generator().unwrap();
    let denominator = u.power(2).unwrap().difference(&c).unwrap();
    let source = rate.quotient(&denominator).unwrap();
    let reduced = normal::reduce(&source).unwrap().unwrap();
    let split = residues::split_logarithms(&u_field, &reduced.poles, 8)
        .unwrap()
        .unwrap();
    assert_eq!(split.modulus.len(), 5);
    assert_eq!(split.terms.len(), 2);
    assert_eq!(split.map.apply(&source).unwrap(), split.derivative);
    assert!(
        residues::split_logarithms(&u_field, &reduced.poles, 2)
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_twisted_rde_combines_a_normal_pole_and_a_special_laurent_mode() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let e_field = x_field
        .hyperexponential(integer(2).product(&x).unwrap())
        .unwrap();
    let e = e_field.generator().unwrap();
    let slope = x.sum(&Value::one()).unwrap().reciprocal().unwrap();
    let at_normal = e.sum(&Value::one()).unwrap().power(-2).unwrap();
    let at_special = x.product(&e.power(-2).unwrap()).unwrap();
    let primitive = at_normal.sum(&at_special).unwrap();
    let source = primitive
        .differential()
        .unwrap()
        .sum(&slope.product(&primitive).unwrap())
        .unwrap();
    let reduced = normal::reduce_twisted(&source, &slope).unwrap().unwrap();
    assert_eq!(reduced.exact, at_normal);
    assert!(
        reduced
            .poles
            .iter()
            .all(|pole| poly::is_zero(&pole.numerator))
    );
    let solution = system::solve_span(&e_field, &slope, &source, &[])
        .unwrap()
        .unwrap();
    assert_eq!(solution, vec![primitive]);
}

#[test]
fn a_relative_kummer_basis_removes_integer_valuation_parts() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
    let t = t_field.generator().unwrap();
    let p = t.sum(&Value::one()).unwrap();
    let q = t.sum(&integer(2)).unwrap();
    let h = p.power(4).unwrap().quotient(&q.power(2).unwrap()).unwrap();
    let equation = vec![h.neg(), Value::zero(), Value::zero(), Value::one()];
    let y_field = t_field.algebraic(equation.clone()).unwrap();
    let y = y_field.generator().unwrap();
    let expected = y.quotient(&p.power(2).unwrap()).unwrap();
    let source = expected.differential().unwrap();
    let found = relative_kummer::solve(&y_field, &t_field, &equation, &Value::zero(), &source)
        .unwrap()
        .unwrap();
    assert_eq!(found, expected);
}

#[test]
fn a_resonant_simple_multiplier_keeps_the_rde_undecided_locally() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
    let t = t_field.generator().unwrap();
    let slope = t.differential().unwrap().quotient(&t).unwrap();
    let source = slope.quotient(&t).unwrap();
    assert!(
        polar_rde::reduce_simple_multiplier(&t_field, &slope, &source)
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_ramified_kummer_fiber_replays_a_nonconstant_pair_of_residues() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
    let t = t_field.generator().unwrap();
    let p = t.sum(&Value::one()).unwrap();
    let h = p
        .power(2)
        .unwrap()
        .product(&t.sum(&integer(2)).unwrap())
        .unwrap();
    let y_field = t_field
        .algebraic(vec![
            h.neg(),
            Value::zero(),
            Value::zero(),
            Value::zero(),
            Value::one(),
        ])
        .unwrap();
    let y = y_field.generator().unwrap();
    let constant_residues = p
        .differential()
        .unwrap()
        .product(&y.power(2).unwrap())
        .unwrap()
        .quotient(&p.power(2).unwrap())
        .unwrap();
    let source = constant_residues.product(&x).unwrap();
    let proof = obstruction::NormalObstruction::prove(&source)
        .unwrap()
        .unwrap();
    assert!(proof.check(&source).unwrap());
    assert!(!proof.check(&constant_residues).unwrap());
    assert!(
        obstruction::NormalObstruction::prove(&constant_residues)
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_non_kummer_cover_uses_its_entire_unramified_residue_algebra() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let t_field = x_field.primitive(x.reciprocal().unwrap()).unwrap();
    let t = t_field.generator().unwrap();
    let p = t.sum(&Value::one()).unwrap();
    let y_field = t_field
        .algebraic(vec![p.clone(), p, Value::zero(), Value::one()])
        .unwrap();
    let y = y_field.generator().unwrap();
    let source = y.quotient(&t).unwrap();
    let constant_residues = source.product(&t.differential().unwrap()).unwrap();
    let proof = obstruction::NormalObstruction::prove(&source)
        .unwrap()
        .unwrap();
    assert!(proof.check(&source).unwrap());
    assert!(!proof.check(&constant_residues).unwrap());
    assert!(
        obstruction::NormalObstruction::prove(&constant_residues)
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_rational_rde_over_an_effective_constant_field_reaches_the_exact_connection() {
    let constants =
        Field::number_field(&[-Q::from_integer(2.into()), Q::zero(), Q::one()]).unwrap();
    let a = constants.generator().unwrap();
    let field = constants.variable().unwrap();
    let x = field.generator().unwrap();
    let p = x.sum(&a).unwrap();
    let slope = a
        .product(&x)
        .unwrap()
        .sum(&p.reciprocal().unwrap())
        .unwrap();
    let exact = x
        .sum(&Value::one())
        .unwrap()
        .quotient(&p.power(2).unwrap())
        .unwrap();
    let source = exact
        .differential()
        .unwrap()
        .sum(&slope.product(&exact).unwrap())
        .unwrap();
    let solved = system::solve_span(&field, &slope, &source, &[])
        .unwrap()
        .unwrap();
    assert_eq!(solved, vec![exact]);
}

#[test]
fn coupled_mode_obstruction_replays_over_an_algebraic_connection() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let radicand = x.power(2).unwrap().sum(&Value::one()).unwrap();
    let root_field = x_field
        .algebraic(vec![radicand.neg(), Value::zero(), Value::one()])
        .unwrap();
    let root = root_field.generator().unwrap();
    let slope = integer(2).product(&x).unwrap();
    let exponential = root_field.hyperexponential(slope).unwrap();
    let t = exponential.generator().unwrap();
    let source = root.product(&t).unwrap();
    let proof = obstruction::MonomialObstruction::prove(&source, None)
        .unwrap()
        .unwrap();
    assert!(proof.check(&source).unwrap());

    let exact = source.differential().unwrap();
    assert!(!proof.check(&exact).unwrap());
    assert!(
        obstruction::MonomialObstruction::prove(&exact, None)
            .unwrap()
            .is_none()
    );
}

#[test]
fn exp_atan_algebraic_rde_direct_tower() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let one_plus_x2 = x.power(2).unwrap().sum(&Value::one()).unwrap();
    let y_field = x_field
        .algebraic(vec![one_plus_x2.neg(), Value::zero(), Value::one()])
        .unwrap();
    let y = y_field.generator().unwrap();
    let rate = y.power(-2).unwrap();
    let t_field = y_field.hyperexponential(rate).unwrap();
    let t = t_field.generator().unwrap();
    let integrand = x
        .product(&t)
        .unwrap()
        .quotient(&y.power(3).unwrap())
        .unwrap();
    let solved = system::integrate(&integrand, &x_field).unwrap().unwrap();
    let expected = x
        .difference(&Value::one())
        .unwrap()
        .product(&t)
        .unwrap()
        .quotient(&integer(2).product(&y).unwrap())
        .unwrap();
    assert_eq!(solved, expected);
    assert_eq!(solved.differential().unwrap(), integrand);
}

#[test]
fn expression_lowers_and_integrates_exp_atan_directly() {
    use crate::graph::Cx;
    use crate::graph::Engine;
    use crate::graph::Env;
    use crate::graph::Graph;
    use crate::graph::Number;
    use crate::rules::calculus::integrate::Functions;

    let mut graph = Graph::new();
    let engine = Engine::install(&mut graph, &[crate::rules::calculus::calculus()]).unwrap();
    let input = graph.parse("x * exp(atan(x)) / (1 + x^2)^(3/2)").unwrap();
    let x = graph.parse("x").unwrap();
    let env = Env::symbolic();
    let mut cx = Cx {
        graph: &mut graph,
        engine: &engine,
        env: &env,
    };
    let op = cx.graph.ops().lookup("integral").unwrap();
    let functions = *cx.graph.ops().attr::<Functions>(op).unwrap();
    let (primitive, residual) = reduce_expression(&mut cx, functions, input, x).unwrap();
    assert!(cx.graph.number_of(residual).is_some_and(Number::is_zero));
    let diff = cx.graph.node(functions.diff, &[primitive, x]);
    let diff_s = cx.simplify(diff);
    let input_s = cx.simplify(input);
    if !cx.graph.same(diff_s, input_s) {
        let sym_x = cx.graph.symbol_of(x).unwrap();
        for point in [0.37_f64, 0.91, 1.63] {
            let mut env = Env::symbolic();
            env.bind(sym_x, point);
            let want = cx.graph.eval(input_s, &env).unwrap();
            let got = cx.graph.eval(diff_s, &env).unwrap();
            assert!(
                (want - got).abs() < 1e-10 * (1.0 + want.abs()),
                "at x={point}: diff={} ({got}) vs input={} ({want})",
                cx.graph.display(diff_s),
                cx.graph.display(input_s),
            );
        }
    }
}

#[test]
fn structure_theorem_eliminates_tan_double_angle_and_exp_powers() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let t_field = x_field.tangent(Value::one()).unwrap();
    let t = t_field.generator().unwrap();
    let double_tan = admission::find_tangent_dependency(&t_field, &integer(2))
        .unwrap()
        .unwrap();
    let expected = integer(2)
        .product(&t)
        .unwrap()
        .quotient(&Value::one().difference(&t.power(2).unwrap()).unwrap())
        .unwrap();
    assert_eq!(double_tan, expected);

    let e_field = x_field.hyperexponential(x.clone()).unwrap();
    let e = e_field.generator().unwrap();
    let sq_exp =
        admission::find_hyperexponential_dependency(&e_field, &integer(2).product(&x).unwrap())
            .unwrap()
            .unwrap();
    assert_eq!(sq_exp, e.power(2).unwrap());
}

#[test]
fn tower_cache_rejects_unfinished_values() {
    let x_field = Field::rationals().variable().unwrap();
    let x = x_field.generator().unwrap();
    let unfinished = Value(Form::Unfinished(FieldError::NonUnit));
    let err = normal::gcd(&[x, Value::one()], &[unfinished, Value::one()]).unwrap_err();
    assert_eq!(err, FieldError::NonUnit);
}

#[test]
fn coupled_real_rde_and_tangent_special_reduction() {
    let x_field = Field::rationals().variable().unwrap();
    let t_field = x_field.tangent(Value::one()).unwrap();
    let t = t_field.generator().unwrap();
    // 1 / (1 + t^2) is not reduced by normal::reduce, but polar_rde::reduce_tangent_special
    // handles (1 + t^2)^m for m >= 1 via Coupled Real RDE; for (u + v*t)/(1 + t^2)
    // with exact derivative D(t/(1+t^2)) = (1 - t^2)/(1 + t^2) = 2/(1+t^2) - 1,
    // test D(1/(1+t^2)) = -2*t/(1+t^2).
    let target = integer(-2)
        .product(&t)
        .unwrap()
        .quotient(&Value::one().sum(&t.power(2).unwrap()).unwrap())
        .unwrap();
    let red = polar_rde::reduce_tangent_special(&t_field, &target)
        .unwrap()
        .unwrap();
    assert!(red.remainder.is_zero());
    assert_eq!(red.exact.differential().unwrap(), target);
}

#[test]
fn singular_cubic_detects_a_second_moment_even_on_a_nonintegral_model() {
    // At t=1, Z³−3tZ+2t specializes to (Z−1)²(Z+2). Present the
    // cover by Y=Z/(t−1); the source Y has no visible denominator.
    // Tr((pY/Dp)^1)=0 while Tr((pY/Dp)^2) specializes to 6x².
    let rational = Field::rationals().variable().unwrap();
    let x = rational.generator().unwrap();
    let dt = x.reciprocal().unwrap();
    let middle = rational.primitive(dt.clone()).unwrap();
    let t = middle.generator().unwrap();
    let p = t.difference(&Value::one()).unwrap();
    let constant = integer(2)
        .product(&t)
        .unwrap()
        .quotient(&p.power(3).unwrap())
        .unwrap();
    let linear = integer(-3)
        .product(&t)
        .unwrap()
        .quotient(&p.power(2).unwrap())
        .unwrap();
    let cover = middle
        .algebraic(vec![constant, linear, Value::zero(), Value::one()])
        .unwrap();
    let y = cover.generator().unwrap();
    let proof = obstruction::NormalObstruction::prove(&y).unwrap().unwrap();
    assert!(proof.check(&y).unwrap());
    let corrected = y.product(&dt).unwrap();
    assert!(!proof.check(&corrected).unwrap());
    assert!(
        obstruction::NormalObstruction::prove(&corrected)
            .unwrap()
            .is_none()
    );
}

#[test]
fn singular_projection_checks_all_orders_before_declaring_an_obstruction() {
    let rational = Field::rationals().variable().unwrap();
    let x = rational.generator().unwrap();
    let middle = rational.primitive(x.reciprocal().unwrap()).unwrap();
    let t = middle.generator().unwrap();
    let p = t.sum(&Value::one()).unwrap();
    let cover = middle
        .algebraic(vec![p.clone(), p.clone(), Value::zero(), Value::one()])
        .unwrap();
    let y = cover.generator().unwrap();
    let slope = p.differential().unwrap().quotient(&p).unwrap();
    let simple = x.sum(&y).unwrap().product(&slope).unwrap();
    let proof = obstruction::NormalObstruction::prove(&simple)
        .unwrap()
        .unwrap();
    assert!(proof.check(&simple).unwrap());
    // The projected trace remains 3x, but the second projected trace
    // now contains −2/p. The regularity hypothesis no longer holds.
    let higher = x
        .sum(&y.quotient(&p).unwrap())
        .unwrap()
        .product(&slope)
        .unwrap();
    assert!(
        obstruction::NormalObstruction::prove(&higher)
            .unwrap()
            .is_none()
    );
}

#[test]
fn residue_derivation_follows_the_moving_algebraic_place() {
    let rational = Field::rationals().variable().unwrap();
    let x = rational.generator().unwrap();
    let middle = rational.primitive(x.reciprocal().unwrap()).unwrap();
    let t = middle.generator().unwrap();
    let shifted = t.difference(&x).unwrap();
    let p = shifted.power(2).unwrap().difference(&integer(2)).unwrap();
    let cover = middle
        .algebraic(vec![p.clone(), p.clone(), Value::zero(), Value::one()])
        .unwrap();
    let y = cover.generator().unwrap();
    let slope = p.differential().unwrap().quotient(&p).unwrap();
    let density = |v: &Value| v.sum(&y).unwrap().product(&slope).unwrap();
    // In the fiber δt=1, not Dt=1/x. Thus t−x is constant on both
    // geometric components, but t itself is not.
    assert!(
        obstruction::NormalObstruction::prove(&density(&shifted))
            .unwrap()
            .is_none()
    );
    let source = density(&t);
    let proof = obstruction::NormalObstruction::prove(&source)
        .unwrap()
        .unwrap();
    assert!(proof.check(&source).unwrap());
}
