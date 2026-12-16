//! The `holos` command-line interface, callable as a library function.

mod args;
mod bipersistence;
mod circular_input;
mod class_record;
mod cohomology;
mod compute;
mod cycle_record;
mod dispatch;
mod explicit;
mod input;
mod output;
mod persistent;
mod verify;

pub(crate) use args::*;
pub use dispatch::run_cli;
pub(crate) use input::{read_circular_cocycle, read_proof_input};
