//! Weighted indicial pencils for irregular rational differential systems.
//!
//! In a uniformizer t use the Euler derivation E = t d/dt and write
//! E y = B y + f. At finite p we have t=p and B=p A/p', at infinity
//! t=1/x and B=-x A. Let `h_ij` be the pole order of `B_ij` (signed, so a
//! zero lowers it), including an order-zero derivative on the diagonal.
//!
//! An optimal assignment supplies integer potentials `s_j` and `r_i >= 0`
//! with `h_ij + s_j <= r_i + s_i`. Set `z_i=t^s_i y_i` and multiply row i
//! by `t^r_i`. All resulting coefficients are regular apart from forcing.
//! If z has maximal pole m larger than every scaled forcing order, the
//! vector of coefficients of t^-m is nonzero and is killed by
//!
//! ```text
//!   L(m)_ij = [t^0] t^(r_i+s_i-s_j) B_ij + δ_ij [r_i=0] (m+s_i).
//! ```
//!
//! Thus a nonzero det L bounds m using only positive integral roots and
//! the scaled forcing. Coordinate i has pole order at most `m+s_i`. Zero
//! determinant as a polynomial is inconclusive, never an inconsistency.

use super::Checked;
use super::Coeff;
use super::Frac;
use super::Q;
use super::QPoly;
use super::RdeError;
use super::ResidueField;
use super::check;
use super::checkpoint;
use super::largest_positive_root;
use super::rational_rde;
use super::split_off;
use super::x;

/// Dual Hungarian algorithm on a sparse support, with costs minus the
/// pole orders. Row and column potentials u,v satisfy `u_i+v_j <= -h_ij`,
/// tight along a perfect matching. Hence s=v-min(v), r=-u-v minimizes
/// sum(r) among all integer shears. Diagonal derivative edges guarantee
/// feasibility. Indices break ties deterministically. The input limits
/// of 12 coordinates and degree 192 keep every path cost within i64.
fn potentials(h: &[Vec<Option<i64>>]) -> Checked<(Vec<i64>, Vec<i64>)> {
    let n = h.len();
    let mut u = vec![0; n];
    let mut v = vec![0; n];
    let mut matched = vec![n; n + 1];
    let mut parent = vec![n; n];
    for root in 0..n {
        checkpoint()?;
        matched[n] = root;
        let mut seen = vec![false; n + 1];
        let mut slack = vec![i64::MAX; n];
        let mut column = n;
        loop {
            seen[column] = true;
            let i = matched[column];
            for j in 0..n {
                if !seen[j]
                    && let Some(weight) = h[i][j]
                {
                    let cost = -weight - u[i] - v[j];
                    if cost < slack[j] {
                        slack[j] = cost;
                        parent[j] = column;
                    }
                }
            }
            let (delta, next) = check(
                (0..n)
                    .filter(|&j| !seen[j] && slack[j] != i64::MAX)
                    .map(|j| (slack[j], j))
                    .min(),
            )?;
            u[root] += delta;
            for j in 0..n {
                if seen[j] {
                    u[matched[j]] += delta;
                    v[j] -= delta;
                } else if slack[j] != i64::MAX {
                    slack[j] -= delta;
                }
            }
            column = next;
            if matched[column] == n {
                break;
            }
        }
        while column != n {
            let prev = parent[column];
            matched[column] = matched[prev];
            column = prev;
        }
    }
    let floor = check(v.iter().min().copied())?;
    let shift: Vec<_> = v.iter().map(|&x| x - floor).collect();
    let rows: Vec<_> = u.iter().zip(&v).map(|(&x, &y)| -x - y).collect();
    // Check both dual feasibility and tightness before trusting the bound.
    for j in 0..n {
        let i = matched[j];
        if check(h[i][j])? + shift[j] != rows[i] + shift[i]
            || (0..n).any(|k| h[k][j].is_some_and(|w| w + shift[j] > rows[k] + shift[k]))
        {
            return Err(RdeError::Arithmetic);
        }
    }
    Ok((shift, rows))
}

struct Term {
    order: i64,
    lead: QPoly,
}

/// Signed order and initial coefficient of a nonzero Euler entry.
/// Strip numerator zeros as well: a shear can promote them to the face.
fn initial(
    value: &Frac,
    place: Option<&[Q]>,
    field: ResidueField<'_>,
) -> Checked<Option<Term>> {
    if value.is_zero() {
        return Ok(None);
    }
    let term = if let Some(p) = place {
        let (num, numerator) = split_off(&value.num, p)?;
        let (den, denominator) = split_off(&value.den, p)?;
        let divisor = x::mul(&denominator, &x::derivative(p));
        let inverse = check(x::inverse_mod(&divisor, p))?;
        Term {
            order: den - num - 1,
            lead: field.mul(&numerator, &inverse)?,
        }
    } else {
        let coefficient = check(value.num.last())? / check(value.den.last())?;
        Term {
            order: check(rational_rde::degree_at_infinity(value))? + 1,
            lead: vec![-coefficient],
        }
    };
    Ok(Some(term))
}

/// Interpolate the determinant over the residue field in the binomial
/// basis. Singular samples give zeros, so this needs no generic shift or
/// division by a determinant. Only rows with `r_i=0` contribute a variable.
fn resonance(
    field: ResidueField<'_>,
    pencil: &[Vec<QPoly>],
    rows: &[i64],
) -> Checked<Option<usize>> {
    let degree = rows.iter().filter(|&&r| r == 0).count();
    let mut values = Vec::with_capacity(degree + 1);
    for m in 0..=degree {
        let mut sample = pencil.to_vec();
        for (i, &r) in rows.iter().enumerate() {
            if r == 0 {
                sample[i][i] = x::add(&sample[i][i], &[Q::from_integer(m.into())]);
            }
        }
        values.push(field.determinant(&mut sample)?);
    }
    let mut coordinates = vec![Vec::new(); field.0.len() - 1];
    let mut basis = vec![Q::one()];
    for k in 0..=degree {
        for (poly, c) in coordinates.iter_mut().zip(&values[0]) {
            *poly = x::add(poly, &x::scale(&basis, c));
        }
        for i in 0..degree - k {
            values[i] = x::sub(&values[i + 1], &values[i]);
        }
        basis = x::scale(
            &x::mul(&basis, &[-Q::from_integer(k.into()), Q::one()]),
            &(Q::one() / Q::from_integer((k + 1).into())),
        );
    }
    // A rational integer is a root in the extension iff every residue
    // coordinate vanishes. The gcd implements that intersection.
    let common = coordinates.iter().fold(Vec::new(), |d, c| x::gcd(&d, c));
    if common.is_empty() {
        return Ok(None);
    }
    largest_positive_root(&common).map(Some)
}

pub(super) fn orders(
    a: &[Vec<Frac>],
    b: &[Frac],
    place: Option<&[Q]>,
) -> Checked<Option<Vec<usize>>> {
    let z = [Q::zero(), Q::one()];
    let field = ResidueField(place.unwrap_or(&z));
    let n = b.len();
    let mut support = vec![vec![None; n]; n];
    let mut pencil = vec![vec![Vec::new(); n]; n];
    for (i, row) in a.iter().enumerate() {
        checkpoint()?;
        for (j, entry) in row.iter().enumerate() {
            if let Some(term) = initial(entry, place, field)? {
                support[i][j] = Some(term.order);
                pencil[i][j] = term.lead;
            }
        }
    }
    let mut weights = support.clone();
    for (i, row) in weights.iter_mut().enumerate() {
        row[i] = Some(row[i].unwrap_or(0).max(0));
    }
    let (shift, rows) = potentials(&weights)?;
    let mut forced = 0_i64;
    for i in 0..n {
        let level = rows[i] + shift[i];
        if let Some(f) = initial(&b[i], place, field)? {
            forced = forced.max(f.order - level);
        }
        for j in 0..n {
            if support[i][j] != Some(level - shift[j]) {
                pencil[i][j].clear();
            }
        }
        if rows[i] == 0 {
            pencil[i][i] = x::add(&pencil[i][i], &[Q::from_integer(shift[i].into())]);
        }
    }
    let Some(root) = resonance(field, &pencil, &rows)? else {
        return Ok(None);
    };
    let order = root.max(usize::try_from(forced).map_err(|_| RdeError::Budget)?);
    shift
        .into_iter()
        .map(|s| {
            order
                .checked_add(usize::try_from(s).map_err(|_| RdeError::Arithmetic)?)
                .ok_or(RdeError::Budget)
        })
        .collect::<Checked<Vec<_>>>()
        .map(Some)
}
