//! Continuous homotopy proofs stay in the session. Replay takes the original
//! system and path parameters explicitly. Only affine enclosures restore units.
use super::super::limit;
use super::super::object_dimension;
use super::PolynomialSystem;
use super::dims;
use crate::graph::RuleError;
use crate::graph::rule::Installer;
use crate::kernel::OpError;
use crate::kernel::Value;
use crate::kernels::ball::Cball;
use crate::kernels::homotopy::tube::Monodromy;
use crate::kernels::homotopy::tube::TubeCycle;
use crate::kernels::homotopy::tube::TubeEndpoint;
use crate::kernels::homotopy::tube::TubePath;
use crate::kernels::homotopy::tube::action;
use crate::kernels::homotopy::tube::{
    self,
};
use crate::kernels::rootfind::PolyTerm;
use crate::rules::numerical_abi::codecs::Output;
use crate::rules::numerical_abi::native_object_api::Dynamic;
use crate::rules::numerical_abi::native_object_api::Handle;
use crate::rules::numerical_abi::native_object_api::Many;
use crate::rules::numerical_abi::native_object_api::Maybe;
use crate::rules::numerical_abi::native_object_api::NativeType;
use crate::rules::numerical_abi::native_object_api::NewObject;
use crate::rules::numerical_abi::native_object_api::error;
use crate::rules::numerical_abi::native_object_api::object_binding;
use crate::rules::numerical_abi::native_object_api::{
    self as api,
};
use num_bigint::BigInt;
use num_complex::Complex64;
use std::sync::Arc;

const MAX_STEPS: usize = 32768;
fn budget(
    attempts: usize,
    paths: usize,
    vertices: usize,
) -> Result<(), OpError> {
    limit(vertices, 4096)?;
    limit(paths, 256)?;
    limit(attempts.saturating_mul(paths.max(1)), MAX_STEPS)?;
    Ok(())
}
fn check<T, E: std::fmt::Debug>(r: Result<T, E>) -> Result<T, OpError> {
    r.map_err(|e| error(format!("homotopy tube: {e:?}")))
}
#[allow(
    clippy::arithmetic_side_effects,
    reason = "The 32768-step limit and seven-coordinate bound keep the total below 32 MiB even on 32-bit hosts."
)]
fn path_bytes(p: &TubePath) -> usize {
    // At most seven homogeneous coordinates by PolynomialSystem::validate.
    p.steps.capacity() * size_of::<tube::TubeStep>()
        + p.steps
            .iter()
            .map(|s| {
                (s.middle.capacity() + s.end.capacity()) * size_of::<Complex64>()
                    + s.radii.capacity() * size_of::<f64>()
            })
            .sum::<usize>()
}
macro_rules! proof {
    ($t:ty,$kind:literal,$v:ident,$bytes:expr) => {
        impl NativeType for $t {
            const KIND: &'static str = concat!("rssn/native/discrete/tube/", $kind, "/v1");
            const MAX_BYTES: usize = 32 * 1024 * 1024;

            fn validate(&self) -> Result<(), OpError> {
                limit(self.retained_bytes(), Self::MAX_BYTES)?;
                Ok(())
            }

            #[allow(clippy::arithmetic_side_effects, reason = "The checked proof sizes, 64 loop limit and session memory cap bound each retained allocation.")]
            fn retained_bytes(&self) -> usize {
                let $v = self;
                size_of::<Self>() + $bytes
            }
        }
    };
}
proof!(TubePath, "path", p, path_bytes(p));
proof!(TubeCycle, "cycle", c, path_bytes(&c.path));
struct Endpoint(TubeEndpoint, f64);
proof!(
    Endpoint,
    "endpoint",
    e,
    e.0.homogeneous.capacity() * size_of::<Cball>()
);
struct Batch(Vec<Result<TubePath, tube::TubeError>>);
proof!(
    Batch,
    "batch",
    b,
    b.0.capacity() * size_of::<Result<TubePath, tube::TubeError>>()
        + b.0.iter().flatten().map(path_bytes).sum::<usize>()
);
struct Permutation {
    vertices: Vec<Complex64>,
    proof: Monodromy,
}
proof!(
    Arc<Permutation>,
    "permutation",
    p,
    size_of::<Permutation>()
        + p.vertices.capacity() * size_of::<Complex64>()
        + p.proof.paths.capacity() * size_of::<TubePath>()
        + p.proof.images.capacity() * size_of::<usize>()
        + p.proof.paths.iter().map(path_bytes).sum::<usize>()
);

#[derive(Clone)]
struct Family {
    system: Vec<Vec<PolyTerm>>,
    seed: u64,
    loops: Vec<Arc<Permutation>>,
}
impl Family {
    fn replay(&self) -> Result<action::LoopFamily<'_>, OpError> {
        let mut f = check(action::LoopFamily::new(&self.system, self.seed))?;
        for p in &self.loops {
            check(f.insert(&p.vertices, &p.proof))?;
        }
        Ok(f)
    }
}
proof!(
    Family,
    "family",
    f,
    1024 * 1024
        + f.loops
            .iter()
            .map(NativeType::retained_bytes)
            .sum::<usize>()
);
// The native quotient chain borrows its action. Share the immutable action
// between handles and build the checked chain only within a call.
struct Group(Arc<action::LoopAction>, usize);
proof!(Arc<action::LoopAction>, "action", _a, 1024 * 1024);
proof!(Group, "group", _g, 1024 * 1024);
fn path_count(s: &PolynomialSystem) -> Result<usize, OpError> {
    let equations = s
        .real
        .iter()
        .map(|row| row.iter().map(|t| (t.coef, t.exps.as_slice())));
    Ok(check(crate::kernels::rootfind::total_degree_plan(
        s.n, equations, 16, 256,
    ))?
    .1)
}

object_binding!(
    certify_path,
    "num_native_tube_certify_path",
    "crate::kernels::homotopy::tube::certify_path",
    "Certifies one continuous polygon lift from a zero-based start. Vertices follow the implicit initial zero. At most 32768 attempts.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64,position:usize,vertices:Vec<Complex64>,attempts:usize)->NewObject<TubePath>,
    |ctx, system, seed, position, vertices, attempts| {
        budget(attempts, 1, vertices.len())?;
        system.with(ctx, |s| {
            Ok(NewObject::normalized(
                check(tube::certify_path(
                    &s.real, seed, position, &vertices, attempts,
                ))?
                .0,
            ))
        })
    }
);

object_binding!(
    certify_paths,
    "num_native_tube_certify_paths",
    "crate::kernels::homotopy::tube::certify_paths",
    "Certifies selected starts in order with independent path errors. Retrieve each proof with batch_path. At most 32768 attempts in total.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64,indices:Vec<usize>,vertices:Vec<Complex64>,attempts:usize)->NewObject<Batch>,
    |ctx, system, seed, indices, vertices, attempts| {
        budget(attempts, indices.len(), vertices.len())?;
        system.with(ctx, |s| {
            let paths = check(tube::certify_paths(
                &s.real, seed, &indices, &vertices, attempts,
            ))?;
            Ok(NewObject::normalized(Batch(
                paths.into_iter().map(|r| r.map(|(p, _)| p)).collect(),
            )))
        })
    }
);

object_binding!(
    batch_path,
    "num_native_tube_batch_path",
    "",
    "Returns the path at the supplied zero-based position or reports that lift’s proof failure.",
    false,
    (batch:Handle<Batch>,position:usize)->NewObject<TubePath>,
    |ctx, batch, position| {
        batch.with(ctx, |b| {
            let r =
                b.0.get(position)
                    .ok_or_else(|| error("tube batch position out of range"))?;
            Ok(NewObject::normalized(check(r.clone())?))
        })
    }
);

object_binding!(
    certify_cycle,
    "num_native_tube_certify_cycle",
    "crate::kernels::homotopy::tube::certify_cycle",
    "Certifies the first return of one branch around the target square. The turn count is not a multiplicity claim.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64,position:usize,radius:f64,max_turns:usize,attempts:usize)->NewObject<TubeCycle>,
    |ctx, system, seed, position, radius, max_turns, attempts| {
        budget(attempts, 1, 0)?;
        limit(max_turns, MAX_STEPS)?;
        system.with(ctx, |s| {
            Ok(NewObject::normalized(check(tube::certify_cycle(
                &s.real, seed, position, radius, max_turns, attempts,
            ))?))
        })
    }
);

object_binding!(
    cycle_turns,
    "num_native_tube_cycle_turns",
    "",
    "Returns the certified first-return traversal count.",
    false,
    (proof:Handle<TubeCycle>)->usize,
    |ctx, proof| proof.with(ctx, |p| Ok(p.turns))
);

object_binding!(
    replay_path,
    "num_native_tube_replay_path",
    "crate::kernels::homotopy::tube::replay_path",
    "Checks the entire path proof against the supplied inputs and returns a certified projective endpoint.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64,position:usize,vertices:Vec<Complex64>,proof:Handle<TubePath>)->NewObject<Endpoint>,
    |ctx, system, seed, position, vertices, proof| {
        limit(vertices.len(), 4096)?;
        let d = dims(&system, ctx)?;
        let p = proof.with(ctx, |p| Ok(p.clone()))?;
        system.with(ctx, |s| {
            let end = check(tube::replay_path(&s.real, seed, position, &vertices, &p))?;
            Ok(NewObject::new(Endpoint(end, s.coordinate), vec![d]))
        })
    }
);

object_binding!(
    replay_cycle,
    "num_native_tube_replay_cycle",
    "crate::kernels::homotopy::tube::replay_cycle",
    "Checks the entire cycle proof against the supplied inputs and returns a certified projective endpoint.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64,position:usize,radius:f64,proof:Handle<TubeCycle>)->NewObject<Endpoint>,
    |ctx, system, seed, position, radius, proof| {
        let d = dims(&system, ctx)?;
        let p = proof.with(ctx, |p| Ok(p.clone()))?;
        system.with(ctx, |s| {
            let end = check(tube::replay_cycle(&s.real, seed, position, radius, &p))?;
            Ok(NewObject::new(Endpoint(end, s.coordinate), vec![d]))
        })
    }
);

object_binding!(
    affine,
    "num_native_tube_affine",
    "crate::kernels::homotopy::tube::TubeEndpoint::affine",
    "Returns affine interval enclosures in physical coordinate units. None leaves the affine chart unresolved.",
    false,
    (endpoint:Handle<Endpoint>)->Maybe<Many<NewObject<Cball>>>,
    |ctx, endpoint| {
        let d = object_dimension(&endpoint, ctx)?;
        endpoint.with(ctx, |e| {
            Ok(Maybe(e.0.affine().map(|v| {
                Many(
                    v.into_iter()
                        .map(|b| NewObject::new(b * Cball::point(e.1, 0.0), vec![d.clone()]))
                        .collect(),
                )
            })))
        })
    }
);

object_binding!(
    certify_permutation,
    "num_native_tube_certify_permutation",
    "crate::kernels::homotopy::tube::certify_permutation",
    "Certifies a closed polygon ending at zero from every start using at most 32768 total attempts.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64,vertices:Vec<Complex64>,attempts:usize)->NewObject<Arc<Permutation>>,
    |ctx, system, seed, vertices, attempts| {
        system.with(ctx, |s| {
            budget(attempts, path_count(s)?, vertices.len())?;
            let proof = check(tube::certify_permutation(
                &s.real, seed, &vertices, attempts,
            ))?;
            Ok(NewObject::normalized(Arc::new(Permutation {
                vertices,
                proof,
            })))
        })
    }
);

object_binding!(
    replay_permutation,
    "num_native_tube_replay_permutation",
    "crate::kernels::homotopy::tube::replay_permutation",
    "Replays all lifts and returns zero-based images only after proving bijectivity and the return links.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64,vertices:Vec<Complex64>,proof:Handle<Arc<Permutation>>)->Vec<usize>,
    |ctx, system, seed, vertices, proof| {
        limit(vertices.len(), 4096)?;
        let p = proof.with(ctx, |p| Ok(Arc::clone(p)))?;
        system.with(ctx, |s| {
            check(tube::replay_permutation(&s.real, seed, &vertices, &p.proof))?;
            Ok(p.proof.images.clone())
        })
    }
);

object_binding!(
    cycles,
    "num_native_tube_cycles",
    "crate::kernels::homotopy::tube::Monodromy::cycles",
    "Returns the disjoint cycles of a certified permutation in start indices.",
    false,
    (proof:Handle<Arc<Permutation>>)->Many<Vec<usize>>,
    |ctx, proof| proof.with(ctx, |p| Ok(Many(check(p.proof.cycles())?)))
);

object_binding!(
    family_new,
    "num_native_tube_family_new",
    "crate::kernels::homotopy::tube::action::LoopFamily<'a>::new",
    "Starts an immutable loop family for a normalized polynomial system and seed.",
    false,
    (system:Handle<PolynomialSystem>,seed:u64)->NewObject<Family>,
    |ctx, system, seed| {
        system.with(ctx, |s| {
            check(action::LoopFamily::new(&s.real, seed))?;
            Ok(NewObject::normalized(Family {
                system: s.real.clone(),
                seed,
                loops: Vec::new(),
            }))
        })
    }
);

object_binding!(
    family_insert,
    "num_native_tube_family_insert",
    "crate::kernels::homotopy::tube::action::LoopFamily<'a>::insert",
    "Rechecks a closed-loop proof against the family system and seed and returns an extended family of at most 64 loops.",
    false,
    (family:Handle<Family>,proof:Handle<Arc<Permutation>>)->NewObject<Family>,
    |ctx, family, proof| {
        let p = proof.with(ctx, |p| Ok(Arc::clone(p)))?;
        family.with(ctx, |f| {
            limit(f.loops.len(), 63)?;
            let mut single = check(action::LoopFamily::new(&f.system, f.seed))?;
            check(single.insert(&p.vertices, &p.proof))?;
            let mut next = f.clone();
            next.loops.push(p);
            Ok(NewObject::normalized(next))
        })
    }
);

object_binding!(
    family_decompose,
    "num_native_tube_family_decompose",
    "crate::kernels::homotopy::tube::action::LoopFamily<'a>::decompose",
    "Replays a family and extracts the exact orbit, normal block and quotient decomposition.",
    false,
    (family:Handle<Family>)->NewObject<Arc<action::LoopAction>>,
    |ctx, family| {
        family.with(ctx, |f| {
            Ok(NewObject::normalized(Arc::new(check(
                f.replay()?.decompose(),
            )?)))
        })
    }
);

object_binding!(
    orbits,
    "num_native_tube_orbits",
    "crate::kernels::homotopy::tube::action::LoopAction::orbits",
    "Returns action orbits in order of least start position.",
    false,
    (action:Handle<Arc<action::LoopAction>>)->Many<Vec<u32>>,
    |ctx, action| action.with(ctx, |a| Ok(Many(a.orbits().to_vec())))
);

object_binding!(
    blocks,
    "num_native_tube_blocks",
    "crate::kernels::homotopy::tube::action::LoopAction::blocks",
    "Returns normal blocks with start indices and the alternating factor flag.",
    false,
    (action:Handle<Arc<action::LoopAction>>)->Many<Dynamic>,
    |ctx, action| {
        action.with(ctx, |a| {
            Ok(Many(
                a.blocks()
                    .iter()
                    .map(|b| {
                        Ok(Dynamic(api::record(vec![
                            ("points", Output::encode(b.points.clone())?),
                            ("alternating", Value::Bool(b.alternating)),
                        ])))
                    })
                    .collect::<Result<_, OpError>>()?,
            ))
        })
    }
);

object_binding!(
    kernel_order,
    "num_native_tube_kernel_order",
    "crate::kernels::homotopy::tube::action::LoopAction::kernel_order",
    "Returns the exact normal subgroup order.",
    false,
    (action:Handle<Arc<action::LoopAction>>)->BigInt,
    |ctx, action| action.with(ctx, |a| Ok(BigInt::from(a.kernel_order().clone())))
);

object_binding!(
    quotient_degree,
    "num_native_tube_quotient_degree",
    "crate::kernels::homotopy::tube::action::LoopAction::quotient_degree",
    "Returns the degree of the faithful quotient action.",
    false,
    (action:Handle<Arc<action::LoopAction>>)->usize,
    |ctx, action| action.with(ctx, |a| Ok(a.quotient_degree()))
);

object_binding!(
    group,
    "num_native_tube_group",
    "crate::kernels::homotopy::tube::action::LoopAction::group",
    "Checks a quotient degree limit and constructs an exact loop group capability.",
    false,
    (action:Handle<Arc<action::LoopAction>>,limit_degree:usize)->NewObject<Group>,
    |ctx, action, limit_degree| {
        action.with(ctx, |a| {
            check(a.group(limit_degree))?;
            Ok(NewObject::normalized(Group(Arc::clone(a), limit_degree)))
        })
    }
);

object_binding!(
    group_order,
    "num_native_tube_group_order",
    "crate::kernels::homotopy::tube::action::LoopGroup<'_>::order",
    "Computes the exact order of the verified loop group.",
    false,
    (group:Handle<Group>)->BigInt,
    |ctx, group| group.with(ctx, |g| Ok(BigInt::from(check(g.0.group(g.1))?.order())))
);

object_binding!(
    group_contains,
    "num_native_tube_group_contains",
    "crate::kernels::homotopy::tube::action::LoopGroup<'_>::contains",
    "Tests membership of zero-based images acting on the original start fiber.",
    false,
    (group:Handle<Group>,images:Vec<u32>)->bool,
    |ctx, group, images| group.with(ctx, |g| Ok(check(g.0.group(g.1))?.contains(&images)))
);
pub(super) fn install(i: &mut Installer<'_>) -> Result<(), RuleError> {
    api::install(
        i,
        &[
            &certify_path::BINDING,
            &certify_paths::BINDING,
            &batch_path::BINDING,
            &certify_cycle::BINDING,
            &cycle_turns::BINDING,
            &replay_path::BINDING,
            &replay_cycle::BINDING,
            &affine::BINDING,
            &certify_permutation::BINDING,
            &replay_permutation::BINDING,
            &cycles::BINDING,
            &family_new::BINDING,
            &family_insert::BINDING,
            &family_decompose::BINDING,
            &orbits::BINDING,
            &blocks::BINDING,
            &kernel_order::BINDING,
            &quotient_degree::BINDING,
            &group::BINDING,
            &group_order::BINDING,
            &group_contains::BINDING,
        ],
        "numerical_vector",
    )
}
