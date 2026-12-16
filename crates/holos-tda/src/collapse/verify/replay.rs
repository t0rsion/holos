use std::cmp::Ordering;
use std::collections::BTreeMap;

use super::super::{CollapseCertificate, RemovalStep};
use super::model::{VerifyError, fail};
use super::witness::{check_edge_pair, check_live_value, check_witnesses};

/// True when `(a, lex)` breaks the frozen order after `prev`: value
/// descending, ties by ascending `(v, u)`.
fn breaks_schedule_order(prev: Option<(f64, (usize, usize))>, a: f64, lex: (usize, usize)) -> bool {
    match prev {
        None => false,
        Some((prev_value, prev_index)) => match a.total_cmp(&prev_value) {
            Ordering::Greater => true,
            Ordering::Equal => lex <= prev_index,
            Ordering::Less => false,
        },
    }
}

/// Replay a version 1 certificate: serial passes, each step checked
/// against the graph left by the steps before it.
pub(super) fn replay_serial(
    adj: &mut [BTreeMap<usize, f64>],
    n: usize,
    terminal: f64,
    cert: &CollapseCertificate,
) -> Result<(), VerifyError> {
    let mut prev_pass = 1usize;
    let mut prev_key: Option<(f64, (usize, usize))> = None;
    for (k, step) in cert.steps().iter().enumerate() {
        let pass = serial_pass(k, step, prev_pass)?;
        if pass != prev_pass {
            prev_key = None;
        }
        prev_pass = pass;
        let (u, v, value) = check_ordered_step(adj, n, k, step, pass, prev_key)?;
        prev_key = Some((value, (v, u)));
        check_witnesses(adj, n, terminal, k, (u, v, value), step.witnesses())?;
        adj[u].remove(&v);
        adj[v].remove(&u);
    }
    Ok(())
}

fn serial_pass(k: usize, step: &RemovalStep, previous: usize) -> Result<usize, VerifyError> {
    let pass = step.pass();
    if pass == 0 {
        return Err(fail(
            Some(k),
            "pass number 0 is invalid; passes are 1-based",
        ));
    }
    if k == 0 && pass != 1 {
        return Err(fail(
            Some(k),
            format!("first step is in pass {pass}, expected pass 1"),
        ));
    }
    if pass < previous {
        return Err(fail(
            Some(k),
            format!("pass number {pass} decreases from {previous}"),
        ));
    }
    if pass > previous + 1 {
        return Err(fail(
            Some(k),
            format!("pass number {pass} skips pass {}", previous + 1),
        ));
    }
    Ok(pass)
}

fn check_ordered_step(
    adj: &[BTreeMap<usize, f64>],
    n: usize,
    k: usize,
    step: &RemovalStep,
    pass: usize,
    previous: Option<(f64, (usize, usize))>,
) -> Result<(usize, usize, f64), VerifyError> {
    let (u, v, value) = check_edge_pair(n, k, step)?;
    // `(v, u)` has combinadic order without computing a potentially large index.
    if breaks_schedule_order(previous, value, (v, u)) {
        return Err(fail(
            Some(k),
            format!(
                "edge ({u}, {v}) with value {value} breaks the schedule order within pass {pass}"
            ),
        ));
    }
    check_live_value(adj, k, u, v, value)?;
    Ok((u, v, value))
}
