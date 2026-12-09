//! Extended complex special-function matrix covering Gamma/Beta, Error/Integrals,
//! Bessel/Airy/Kelvin/Struve, Zeta/Polylog, Elliptic/Modular, and Orthogonal
//! Polynomials / Whittaker / Wright Omega.

pub mod bessel_airy;
pub mod elliptic_modular;
pub mod erf_integrals;
pub mod gamma_beta;
pub mod orthopoly_hyper;
pub mod zeta_polylog;

pub use bessel_airy::*;
pub use elliptic_modular::*;
pub use erf_integrals::*;
pub use gamma_beta::*;
pub use orthopoly_hyper::*;
pub use zeta_polylog::*;

#[cfg(test)]
mod nonpos_order_tests {
    use num_complex::Complex64;

    use super::*;
    use crate::kernels::special_ext::polylog_complex;

    fn assert_close(
        got: Complex64,
        want: Complex64,
        label: &str,
    ) {
        let diff = (got - want).norm();
        let tol = 1e-10 * (1.0 + want.norm());
        assert!(diff <= tol, "{label}: got {got}, want {want} (diff={diff})");
    }

    #[test]
    fn gamma_and_beta_nonpos_integer_orders() {
        for z in [Complex64::new(1.5, 0.0), Complex64::new(1.2, 0.7)] {
            let g0 = upper_incomplete_gamma_complex(Complex64::new(0.0, 0.0), z);
            let e1 = exp_integral_en_signed_complex(1, z);
            assert_close(g0, e1, "Gamma(0, z) == E_1(z)");

            let mut prev = g0;
            for k in 1..=3 {
                let s = -f64::from(k);
                let gs = upper_incomplete_gamma_complex(Complex64::new(s, 0.0), z);
                let expected = (prev - z.powf(s) * (-z).exp()) / s;
                assert_close(gs, expected, &format!("Gamma({s}, z) recurrence"));
                prev = gs;

                let sc = Complex64::new(s, 0.0);
                let low = lower_incomplete_gamma_complex(sc, z);
                assert!(!low.is_nan() && !low.is_finite(), "lower({s}, z) = {low}");
                assert_close(
                    reg_lower_gamma_complex(sc, z),
                    Complex64::new(1.0, 0.0),
                    "P(-k, z)",
                );
                assert_close(
                    reg_upper_gamma_complex(sc, z),
                    Complex64::new(0.0, 0.0),
                    "Q(-k, z)",
                );
            }

            let z_b = Complex64::new(0.35, 0.15);
            for a in [0.0, -1.0, -2.0] {
                let ac = Complex64::new(a, 0.0);
                let b_pos = Complex64::new(1.7, 0.0);
                let ib = incomplete_beta_complex(ac, b_pos, z_b);
                assert!(!ib.is_nan(), "B({a}, 1.7; z) is NaN");
                assert_close(
                    reg_beta_complex(ac, b_pos, z_b),
                    Complex64::new(1.0, 0.0),
                    "I_z(-k, b)",
                );
                assert_close(
                    reg_beta_complex(b_pos, ac, z_b),
                    Complex64::new(0.0, 0.0),
                    "I_z(b, -k)",
                );
            }
        }
    }

    #[test]
    fn zeta_lerch_polylog_nonpos_integer_orders() {
        for a in [Complex64::new(0.35, 0.0), Complex64::new(0.4, 0.25)] {
            assert_close(
                hurwitz_zeta_complex(Complex64::new(0.0, 0.0), a),
                Complex64::new(0.5, 0.0) - a,
                "zeta(0, a)",
            );
            assert_close(
                hurwitz_zeta_complex(Complex64::new(-1.0, 0.0), a),
                -(a * a - a + 1.0 / 6.0) / 2.0,
                "zeta(-1, a)",
            );
            assert_close(
                hurwitz_zeta_complex(Complex64::new(-2.0, 0.0), a),
                -(a * a * a - 1.5 * a * a + 0.5 * a) / 3.0,
                "zeta(-2, a)",
            );
            assert_close(
                hurwitz_zeta_complex(Complex64::new(-3.0, 0.0), a),
                -(a.powi(4) - 2.0 * a.powi(3) + a * a - 1.0 / 30.0) / 4.0,
                "zeta(-3, a)",
            );
        }

        let z = Complex64::new(0.3, -0.2);
        let a = Complex64::new(0.7, 0.1);
        let one = Complex64::new(1.0, 0.0);
        assert_close(
            lerch_phi_complex(z, Complex64::new(0.0, 0.0), a),
            one / (one - z),
            "Phi(z, 0, a)",
        );
        assert_close(
            lerch_phi_complex(z, Complex64::new(-1.0, 0.0), a),
            (a + (one - a) * z) / (one - z).powi(2),
            "Phi(z, -1, a)",
        );
        assert_close(
            lerch_phi_complex(z, Complex64::new(-2.0, 0.0), a),
            (a * a + (one + 2.0 * a - 2.0 * a * a) * z + (one - a).powi(2) * z * z)
                / (one - z).powi(3),
            "Phi(z, -2, a)",
        );

        assert_close(
            polylog_complex(Complex64::new(0.0, 0.0), z),
            z / (one - z),
            "Li_0",
        );
        assert_close(
            polylog_complex(Complex64::new(-1.0, 0.0), z),
            z / (one - z).powi(2),
            "Li_-1",
        );
        assert_close(
            polylog_complex(Complex64::new(-2.0, 0.0), z),
            z * (one + z) / (one - z).powi(3),
            "Li_-2",
        );
        assert_close(
            polylog_complex(Complex64::new(-3.0, 0.0), z),
            z * (one + 4.0 * z + z * z) / (one - z).powi(4),
            "Li_-3",
        );
    }

    #[test]
    fn exp_integral_spherical_and_hyp0f1_nonpos_orders() {
        let z = Complex64::new(1.4, -0.3);
        let ez = (-z).exp();
        assert_close(
            exp_integral_en_signed_complex(-1, z),
            ez * (1.0 / z + 1.0 / (z * z)),
            "E_-1(z)",
        );
        assert_close(
            exp_integral_en_signed_complex(-2, z),
            ez * (1.0 / z + 2.0 / (z * z) + 2.0 / (z * z * z)),
            "E_-2(z)",
        );

        let zero = Complex64::new(0.0, 0.0);
        let jn_neg = spherical_jn_complex(-1, zero);
        let in_neg = spherical_in_complex(-1, zero);
        assert!(!jn_neg.is_nan() && !jn_neg.is_finite());
        assert!(!in_neg.is_nan() && !in_neg.is_finite());

        assert_close(
            hyp0f1_complex(zero, zero),
            Complex64::new(1.0, 0.0),
            "0F1(0; 0)",
        );
        let h_pole = hyp0f1_complex(Complex64::new(-1.0, 0.0), z);
        assert!(!h_pole.is_nan() && !h_pole.is_finite());
    }
}
