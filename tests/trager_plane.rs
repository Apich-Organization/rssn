//! Trager certificates for plane curves whose Jacobian order requires
//! more than the small-genus exhaustive point-counting budget.

use rssn::api::Config;
use rssn::api::IntegrationDecision;
use rssn::api::IntegrationObstructionScope;
use rssn::api::Session;

#[test]
fn genus_six_plane_nonprincipality_replays_through_the_public_api() {
    let session = Session::new();
    let config = Config::new();
    let x = session.sym("x");
    // The chosen branch lies on
    // Y^5 - 2xY^4 + xY^3 + (x^2-2x^4-1)Y - x^5 = 0.
    // At x=0 the residues are +1 at Y=1, -1 at Y=-1, and
    // zero at Y=0 and on the closed fiber Y^2+1=0.
    let y = "root_of(1,-x^5,x^2-2*x^4-1,0,x,-2*x,1)";
    let separant = format!("5*{y}^4-8*x*{y}^3+3*x*{y}^2+x^2-2*x^4-1");
    let differential = format!("2*{y}*({y}^2+1)/(x*({separant}))");
    let input = session.parse(&differential).unwrap();
    let decision = session
        .analyze_elementary_integral(input, x, &config)
        .unwrap();
    let IntegrationDecision::ProvenObstruction {
        scope: IntegrationObstructionScope::AlgebraicDifferential,
        certificate,
    } = decision
    else {
        panic!("expected a genus-six divisor obstruction, got {decision:?}");
    };
    assert!(
        session
            .check_integration_obstruction(input, x, &config, &certificate)
            .unwrap()
    );
    let other = session.parse(&format!("({differential})+1")).unwrap();
    assert!(
        !session
            .check_integration_obstruction(other, x, &config, &certificate)
            .unwrap()
    );
}
