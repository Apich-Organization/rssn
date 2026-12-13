//! Regression vectors for the completion boundary and the two independent
//! kinds of specialisation failure (a singular line and a bad modular ray).

use super::super::WORD_PRIMES;
use super::super::factor_checked;
use super::super::weights;
use super::CAP;
use super::MAX_SUBSETS;
use super::Number;
use super::Poly;
use super::factor;

fn integer(n: i64) -> Poly {
    Poly::constant(Number::from(n))
}

#[test]
fn units_and_monomial_content() -> Result<(), &'static str> {
    for value in [0, -3, 1] {
        assert_eq!(
            factor_checked(&integer(value), &[]),
            Some((Number::from(value), Vec::new()))
        );
    }
    let scale = Number::fraction(-2, 9).ok_or("rational unit")?;
    let input = Poly::monomial(vec![(2, 3), (6, 5)], scale.clone());
    let (unit, factors) = factor_checked(&input, &[2, 6]).ok_or("monomial")?;
    assert_eq!(unit, scale);
    assert_eq!(
        factors,
        vec![(Poly::generator(2), 3), (Poly::generator(6), 5)]
    );
    Ok(())
}

#[test]
fn sparse_product_outside_kronecker_box() -> Result<(), &'static str> {
    let x = Poly::generator(0);
    let sum = (1..13).fold(Poly::zero(), |s, i| s.add(&Poly::generator(i)));
    let a = x.add(&sum).add(&integer(1));
    let b = x.sub(&sum).add(&integer(2));
    let input = a.mul(&b, CAP).ok_or("product")?;
    let vars = input.support();
    assert!(weights(&input, &vars).is_none());
    let (unit, pieces) = factor_checked(&input, &vars).ok_or("checked lift")?;
    assert_eq!(unit, Number::from(1));
    assert_eq!(pieces.len(), 2);
    assert!(pieces.contains(&(a, 1)));
    assert!(pieces.contains(&(b, 1)));
    Ok(())
}

#[test]
fn false_sections_require_recombination() -> Result<(), &'static str> {
    let x2 = Poly::monomial(vec![(0, 2)], Number::from(1));
    let a = x2.sub(&integer(1)).sub(&Poly::generator(1));
    let b = x2.sub(&integer(4)).sub(&Poly::generator(2));
    let input = a.mul(&b, CAP).ok_or("product")?;
    // At Y=Z=0 the four labels are X±1, X±2. Each pair belongs together.
    let mut work = 0;
    let factors = factor(&input, &mut work).ok_or("recombination")?;
    assert_eq!(factors.len(), 2);
    assert!(factors.contains(&a));
    assert!(factors.contains(&b));
    Ok(())
}

#[test]
fn modular_collision_cannot_prove_irreducibility() -> Result<(), &'static str> {
    let x2 = Poly::monomial(vec![(0, 2)], Number::from(1));
    let y = Poly::generator(1);
    let f = x2.sub(&integer(1));
    // The t^2 equation forces the two labels together without a trial.
    let regular = f.sub(&y);
    let mut work = MAX_SUBSETS;
    assert_eq!(factor(&regular, &mut work), Some(vec![regular.clone()]));
    // Reduction at the first prime erases the entire auxiliary term.
    // The remaining split needs an exact test of the zero tail.
    let bad = f.sub(&y.scale(&Number::from(WORD_PRIMES[0] as i64)));
    assert!(factor(&bad, &mut work).is_none());
    work = 0;
    let factors = factor(&bad, &mut work).ok_or("exact zero tail")?;
    assert_eq!(work, 1);
    assert_eq!(factors, vec![bad]);
    Ok(())
}

#[test]
fn shear_restores_nonconstant_leading_coefficients() -> Result<(), &'static str> {
    let x = Poly::generator(0);
    let y = Poly::generator(1);
    let z = Poly::generator(2);
    let a = x.mul(&y, CAP).ok_or("xy")?.add(&z).add(&integer(1));
    let b = x
        .add(&y.scale(&Number::from(2)))
        .add(&z.scale(&Number::from(3)))
        .add(&integer(4));
    let unit = Number::fraction(-7, 5).ok_or("rational unit")?;
    let f = a.mul(&b, CAP).ok_or("product")?.scale(&unit);
    let (scale, pieces) = factor_checked(&f, &f.support()).ok_or("shear inversion")?;
    assert_eq!(scale, unit);
    assert_eq!(pieces.len(), 2);
    assert!(pieces.contains(&(a, 1)));
    assert!(pieces.contains(&(b, 1)));
    Ok(())
}

#[test]
fn singular_sections_and_multiplicity() -> Result<(), &'static str> {
    let x = Poly::generator(0);
    let y = Poly::generator(1);
    let a = x.add(&y);
    let b = x.sub(&y);
    let square_free = a.mul(&b, CAP).ok_or("product")?;
    // The first line is singular. Translating the section separates it.
    assert_eq!(factor(&square_free, &mut 0).ok_or("shift")?.len(), 2);
    let f = square_free.mul(&a, CAP).ok_or("multiplicity")?;
    assert!(factor(&f, &mut 0).is_none());
    let (_, pieces) = factor_checked(&f, &f.support()).ok_or("derivative split")?;
    assert_eq!(pieces.len(), 2);
    assert!(pieces.contains(&(a, 2)));
    assert!(pieces.contains(&(b, 1)));
    Ok(())
}
