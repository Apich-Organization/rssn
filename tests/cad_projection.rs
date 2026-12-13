//! Public CAD sampling must agree across dimensions and projection orders.

use rssn::api::Config;
use rssn::api::Session;

fn samples(
    polys: &str,
    vars: &str,
) -> Vec<Vec<String>> {
    let session = Session::new();
    let source = format!("cad(list({polys}), list({vars}))");
    let result = session
        .compute(session.parse(&source).expect("CAD request"), &Config::new())
        .expect("CAD result")
        .term;
    assert_eq!(result.op_name().as_ref(), "list", "{source}: {result}");
    result
        .children()
        .into_iter()
        .map(|point| {
            assert_eq!(point.op_name().as_ref(), "list");
            let coords = point.children();
            assert_eq!(coords.len(), vars.split(',').count());
            coords.iter().map(ToString::to_string).collect()
        })
        .collect()
}

#[test]
fn unused_final_variable_preserves_every_plane_cell() {
    // #448. The full coefficient set splits x at 0. Adding the line
    // introduces a second split at 1 via the pairwise resultant.
    for (polys, count) in [("x^2-y", 9), ("x^2-y, x-y", 21)] {
        let plane = samples(polys, "x,y");
        assert_eq!(plane.len(), count, "{plane:?}");
        let mut space = samples(polys, "x,y,z");
        for point in &mut space {
            assert_eq!(point.pop().as_deref(), Some("0"));
        }
        assert_eq!(plane, space);
    }
}

#[test]
fn repeating_or_reordering_constraints_preserves_samples() {
    let baseline = samples("x^2-y, x-y", "x,y");
    assert_eq!(samples("x-y, x^2-y, x-y", "x,y"), baseline);
    assert_eq!(samples("(x-y)^2, x^2-y", "x,y"), baseline);
}
