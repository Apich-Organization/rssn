//! Check the full eigenpairs for a symmetric matrix with irreducible cubic spectrum.
use rssn::api::Config;
use rssn::api::Session;

#[test]
fn trigonometric_eigenvectors_span_the_three_distinct_eigenspaces() {
    let matrix = [[4., 1., 2.], [1., 5., 3.], [2., 3., 6.]];
    let session = Session::new();
    let request = session
        .parse("eigenvects(list(list(4,1,2),list(1,5,3),list(2,3,6)))")
        .unwrap();
    let answer = session.compute(request, &Config::new()).unwrap();
    assert!(answer.reduced);
    let entries = answer.term.children();
    assert_eq!(entries.len(), 3);
    let mut eigenvalues = Vec::<f64>::new();
    for entry in entries {
        let fields = entry.children();
        assert_eq!(fields.len(), 3);
        let lambda = fields[0].eval(&[]).unwrap();
        assert!(
            lambda.is_finite()
                && eigenvalues
                    .iter()
                    .all(|other| (other - lambda).abs() > 1e-8)
        );
        eigenvalues.push(lambda);
        assert_eq!(fields[1].eval(&[]), Some(1.0));
        let basis = fields[2].children();
        assert_eq!(basis.len(), 1);
        let vector = basis[0]
            .children()
            .into_iter()
            .map(|t| t.eval(&[]).unwrap())
            .collect::<Vec<_>>();
        assert_eq!(vector.len(), 3);
        let norm = vector.iter().map(|v| v * v).sum::<f64>().sqrt();
        assert!(norm.is_finite() && norm > 0.);
        for (row, coordinate) in matrix.iter().zip(&vector) {
            let product = row.iter().zip(&vector).map(|(a, b)| a * b).sum::<f64>();
            assert!(
                (product - lambda * coordinate).abs() < 1e-11 * norm,
                "{entry}"
            );
        }
    }
}
