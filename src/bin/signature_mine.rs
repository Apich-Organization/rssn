//! Mines `signatures.witnessed.json` from sort traces.
//!
//! ```text
//! bazel run //:refresh_witness
//! bazel test //:witness_test   # replay the shipped table
//! ```
//!
//! The refresh workflow records the sorts of requests and answers while the
//! test suite exercises the operators. It keeps only the answers that a fresh
//! engine reproduces. See `rssn::kernel::sort` for the design.
//!
//! Exit status: `0` on success, `1` when `--check` finds a witness that no
//! longer replays, `2` when the tool could not run.

use std::collections::BTreeMap;
use std::process::ExitCode;
use std::sync::Arc;
use std::sync::atomic::AtomicBool;
use std::sync::atomic::Ordering;
use std::sync::mpsc::RecvTimeoutError;
use std::time::Duration;

use rssn::graph::Arity;
use rssn::graph::Budget;
use rssn::graph::Engine;
use rssn::graph::Env;
use rssn::graph::Graph;
use rssn::graph::NodeId;
use rssn::graph::Saturate;
use rssn::kernel::Signature;
use rssn::kernel::sort;
use rssn::kernel::sort::Candidate;
use rssn::kernel::sort::Fact;
use rssn::kernel::sort::Replay;
use rssn::kernel::sort::Sort;

const OUTPUT: &str = "signatures.witnessed.json";

// A probe can enter a kernel between budget checks. Cancel its whole
// execution scope on timeout, including any cooperating Rayon workers.
// Never join an unresponsive kernel on the deadline path.
fn replay_with_deadline<T: Send + 'static>(
    deadline: Duration,
    probe: impl FnOnce() -> T + Send + 'static,
) -> Result<T, RecvTimeoutError> {
    let token = Arc::new(AtomicBool::new(false));
    let worker_token = Arc::clone(&token);
    let (sender, receiver) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _scope = rssn::cancellation::install(worker_token);
        let _ = sender.send(probe());
    });
    let outcome = receiver.recv_timeout(deadline);
    if outcome.is_err() {
        token.store(true, Ordering::Relaxed);
    }
    outcome
}

/// Check the replacement against the registration, independently of any
/// witnesses embedded in the binary that is generating it.
fn uncovered(
    template: &Graph,
    table: &sort::WitnessedTable,
) -> Vec<String> {
    use rssn::kernel::SignatureSource;
    template.ops().iter().filter_map(|(_, desc)| {
        let (_, source) = rssn::kernel::infer::signatures(desc);
        if matches!(source, SignatureSource::Declared | SignatureSource::Overlay) {
            return None;
        }
        let covered = table.ops.get(desc.name.as_ref()).is_some_and(|entries| {
            entries.iter().any(|entry| {
                !entry.refines && !entry.witnesses.is_empty() && matches!(desc.arity, Arity::Fixed(n)
                    if entry.signature.variadic.is_none() && entry.signature.params.len() == usize::from(n))
            })
        });
        (!covered).then(|| desc.name.to_string())
    }).collect()
}

fn replace_table(
    path: &std::path::Path,
    json: &str,
) -> std::io::Result<()> {
    use std::io::Write;
    let pending = path.with_extension(format!("json.{}.tmp", std::process::id()));
    let mut file = std::fs::File::create_new(&pending)?;
    let result = writeln!(file, "{json}").and_then(|()| file.sync_all());
    drop(file);
    let result = result.and_then(|()| std::fs::rename(&pending, path));
    if result.is_err() {
        let _ = std::fs::remove_file(pending);
    }
    result
}

fn main() -> ExitCode {
    let mut check = false;
    let mut output = OUTPUT.to_owned();
    let mut inputs = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(argument) = args.next() {
        match argument.as_str() {
            | "--check" => check = true,
            | "--output" | "-o" => {
                let Some(path) = args.next() else {
                    eprintln!("signature-mine: --output needs a path");
                    return ExitCode::from(2);
                };
                output = path;
            },
            | "--help" | "-h" => {
                println!(
                    "usage: signature-mine [--output FILE] TRACE...\n       signature-mine --check"
                );
                return ExitCode::SUCCESS;
            },
            | other => inputs.push(other.to_owned()),
        }
    }

    let sets = rssn::rules::standard();
    let mut template = Graph::new();
    let engine = match Engine::install(&mut template, &sets) {
        | Ok(engine) => engine,
        | Err(error) => {
            eprintln!("signature-mine: the standard rule sets do not install: {error}");
            return ExitCode::from(2);
        },
    };
    // A witness is a call a test already answered; a generous but bounded
    // budget keeps one pathological replay from stalling the run.
    let budget = Budget {
        time_limit: Some(Duration::from_secs(20)),
        ..Budget::default()
    };
    let engine = Arc::new(engine);
    let failed = std::cell::Cell::new(false);
    let run = |graph: &mut Graph, root: NodeId| {
        if failed.get() {
            return;
        }
        let mut owned = graph.clone();
        let (engine, budget) = (Arc::clone(&engine), budget.clone());
        let outcome = replay_with_deadline(Duration::from_secs(45), move || {
            engine.run(&mut owned, &[root], &Env::symbolic(), &Saturate, &budget);
            owned
        });
        match outcome {
            | Ok(done) => *graph = done,
            | Err(error) => {
                failed.set(true);
                let reason = match error {
                    | RecvTimeoutError::Timeout => "cancelled after 45 seconds",
                    | RecvTimeoutError::Disconnected => "worker exited without returning a result",
                };
                eprintln!("signature-mine: probe {reason} for {}", graph.display(root));
            },
        }
    };

    if check {
        let status = check_shipped(&template, &run);
        return if failed.get() {
            ExitCode::from(2)
        } else {
            status
        };
    }
    if inputs.is_empty() {
        eprintln!("signature-mine: give at least one trace file (see --help)");
        return ExitCode::from(2);
    }

    let mut facts: Vec<Fact> = Vec::new();
    let mut malformed = 0_usize;
    for path in &inputs {
        let text = match std::fs::read_to_string(path) {
            | Ok(text) => text,
            | Err(error) => {
                eprintln!("signature-mine: cannot read {path}: {error}");
                return ExitCode::from(2);
            },
        };
        for line in text.lines() {
            match Fact::parse(line) {
                | Some(fact) => facts.push(fact),
                | None => malformed += 1,
            }
        }
    }
    // A fact about an operator this build does not have is not evidence.
    facts.retain(|fact| template.ops().lookup(&fact.op).is_some());
    if malformed != 0 || facts.is_empty() {
        eprintln!(
            "signature-mine: {} malformed lines, {} usable facts, leaving {output} unchanged",
            malformed,
            facts.len()
        );
        return ExitCode::from(2);
    }
    let mut facts = sort::canonical_trace(&facts);

    let existing = |name: &str, arity: usize, variadic: bool| -> Vec<Signature> {
        template
            .ops()
            .lookup_all(name)
            .iter()
            .map(|&id| template.ops().get(id))
            .filter(|desc| {
                match desc.arity {
                    | Arity::Fixed(n) => !variadic && n as usize == arity,
                    | Arity::Variadic => variadic,
                }
            })
            .flat_map(|desc| {
                // Only what the registration itself states: the shipped
                // witnessed overloads are being replaced, not extended.
                if !desc.overloads.is_empty() {
                    desc.overloads.clone()
                } else {
                    rssn::kernel::infer::derive(desc).unwrap_or_default()
                }
            })
            .collect()
    };
    let binder = |name: &str| -> Option<usize> {
        template
            .ops()
            .lookup(name)
            .and_then(|id| template.ops().get(id).binder)
            .map(|b| usize::from(b.var))
    };
    // Operators with a declared or overlay signature are already typed by
    // hand; mining them would only add noise next to a deliberate choice.
    facts.retain(|fact| {
        template.ops().lookup_all(&fact.op).iter().all(|&id| {
            let desc = template.ops().get(id);
            desc.overloads.is_empty()
                && rssn::kernel::infer::signatures(desc).1 != rssn::kernel::SignatureSource::Overlay
        })
    });

    let (table, stats) = sort::mine(&template, &facts, &existing, &binder, &run);
    if failed.get() || table.ops.is_empty() {
        eprintln!("signature-mine: incomplete or empty replay, leaving {output} unchanged");
        return ExitCode::from(2);
    }
    let path = std::path::Path::new(&output);
    if path.file_name().is_some_and(|name| name == OUTPUT) {
        let missing = uncovered(&template, &table);
        if !missing.is_empty() {
            eprintln!(
                "signature-mine: missing evidence for {}, leaving {output} unchanged",
                missing.join(", ")
            );
            return ExitCode::from(2);
        }
    }
    let json = match serde_json::to_string_pretty(&table) {
        | Ok(json) => json,
        | Err(error) => {
            eprintln!("signature-mine: cannot encode the table: {error}");
            return ExitCode::from(2);
        },
    };
    if let Err(error) = replace_table(path, &json) {
        eprintln!("signature-mine: cannot write {output}: {error}");
        return ExitCode::from(2);
    }
    println!(
        "signature-mine: {} facts ({} malformed lines), {} candidates",
        stats.facts, malformed, stats.candidates
    );
    println!(
        "  kept {} signatures for {} operators ({} refine the result of a registered overload)",
        stats.kept, stats.ops, stats.refinements
    );
    println!(
        "  {} calls were not answered by the full engine, {} candidates would be ambiguous or \
         redundant, {} results were widened by probing",
        stats.unconfirmed, stats.incoherent, stats.widened
    );
    println!("  wrote {output}");
    ExitCode::SUCCESS
}

/// Replays every shipped witness; reports the ones that no longer hold.
fn check_shipped(
    template: &Graph,
    run: &dyn Fn(&mut Graph, NodeId),
) -> ExitCode {
    let table = sort::shipped();
    let mut failures: BTreeMap<String, String> = BTreeMap::new();
    for name in uncovered(template, table) {
        failures.insert(name, "missing witnessed overload".to_owned());
    }
    let mut replayed = 0_usize;
    for (name, entries) in &table.ops {
        let exported = template.ops().lookup_all(name).iter().any(|&id| {
            let desc = template.ops().get(id);
            let (_, source) = rssn::kernel::infer::signatures(desc);
            source == rssn::kernel::SignatureSource::Witnessed
                && sort::witnessed_for(desc).len() == entries.len()
        });
        if !exported {
            failures.insert(name.clone(), "obsolete or incompatible evidence".to_owned());
            continue;
        }
        for entry in entries {
            if entry.witnesses.is_empty() {
                failures.insert(name.clone(), "signature has no replay inputs".to_owned());
                continue;
            }
            let Some(result) = Sort::parse(&entry.result) else {
                failures.insert(name.clone(), format!("unreadable sort `{}`", entry.result));
                continue;
            };
            let params: Option<Vec<Sort>> = entry.params.iter().map(|p| Sort::parse(p)).collect();
            let Some(params) = params else {
                failures.insert(name.clone(), "unreadable parameter sort".to_owned());
                continue;
            };
            let candidate = Candidate {
                op: name.clone(),
                variadic: entry.signature.variadic.is_some(),
                params,
                result,
                facts: Vec::new(),
            };
            for witness in &entry.witnesses {
                let fact = Fact {
                    op: name.clone(),
                    variadic: candidate.variadic,
                    params: candidate.params.clone(),
                    result: candidate.result.clone(),
                    witness: witness.input.clone(),
                };
                replayed += 1;
                match sort::replay(template, &candidate, &fact, run) {
                    | Replay::Confirmed(_) => {},
                    | Replay::Refuted(why) | Replay::Unusable(why) => {
                        failures.insert(name.clone(), format!("{}: {why}", witness.input));
                    },
                }
            }
        }
    }
    if failures.is_empty() {
        println!(
            "signature-mine: {replayed} witnesses of {} operators replay",
            table.ops.len()
        );
        return ExitCode::SUCCESS;
    }
    for (name, why) in &failures {
        eprintln!("signature-mine: {name}: {why}");
    }
    eprintln!(
        "signature-mine: witness check failed for {} operators; re-run the miner",
        failures.len()
    );
    ExitCode::from(1)
}

#[cfg(test)]
mod tests {
    use super::Duration;
    use super::RecvTimeoutError;
    use super::replay_with_deadline;

    #[test]
    fn embedded_witnesses_cannot_hide_a_partial_replacement() {
        let mut graph = super::Graph::new();
        super::Engine::install(&mut graph, &rssn::rules::standard()).expect("standard operators");
        let empty = super::sort::WitnessedTable::default();
        let uncovered = super::uncovered(&graph, &empty);
        assert!(uncovered.iter().any(|name| name == "factorint"));
        assert!(!uncovered.iter().any(|name| name == "inverse"));
        assert!(!uncovered.iter().any(|name| name.starts_with("num_")));

        // Refinements alone leave the manifest with a Derived signature.
        let mut table = super::sort::shipped().clone();
        assert!(
            !super::uncovered(&graph, &table)
                .iter()
                .any(|name| name == "factorint")
        );
        for entry in table.ops.get_mut("factorint").expect("factorint evidence") {
            entry.refines = true;
        }
        assert!(
            super::uncovered(&graph, &table)
                .iter()
                .any(|name| name == "factorint")
        );
    }

    #[test]
    fn writing_a_table_replaces_the_whole_file() {
        let path =
            std::env::temp_dir().join(format!("rssn-witness-test-{}.json", std::process::id()));
        let file = std::fs::File::create_new(&path).expect("fresh test path");
        drop(file);
        super::replace_table(&path, "[]").expect("replace");
        let data = std::fs::read_to_string(&path).expect("read result");
        std::fs::remove_file(path).expect("cleanup");
        assert_eq!(data, "[]\n");
    }

    #[test]
    fn deadline_cancels_the_worker_scope() {
        let (ack, completed) = std::sync::mpsc::channel();
        let result = replay_with_deadline(Duration::ZERO, move || {
            let start = std::time::Instant::now();
            while !rssn::cancellation::is_cancelled() && start.elapsed() < Duration::from_secs(5) {
                std::thread::yield_now();
            }
            let _ = ack.send(rssn::cancellation::is_cancelled());
        });
        assert_eq!(result, Err(RecvTimeoutError::Timeout));
        assert_eq!(completed.recv_timeout(Duration::from_secs(10)), Ok(true));
    }

    #[test]
    fn probe_can_return_normally() {
        assert_eq!(
            replay_with_deadline(Duration::from_secs(10), rssn::cancellation::is_cancelled),
            Ok(false)
        );
    }
}
