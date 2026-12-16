//! CLI entry point shared by the binary and the Python bindings.

use clap::{CommandFactory, FromArgMatches, Subcommand};

use super::{args::*, bipersistence, cohomology, compute, explicit, persistent, verify};

#[derive(Subcommand)]
enum Workflow {
    Cohomology(CohomologyCli),
    Circular(CircularCli),
    MaxVertices(MaxVerticesCli),
    ListClasses(ListClassesCli),
    PersistentClass(PersistentClassCli),
    PersistentCircular(PersistentCircularCli),
    Bipersistence(bipersistence::BipersistenceCli),
    VerifyCollapse(VerifyCli),
    Explicit(ExplicitCli),
}

/// Run the `holos` CLI on `argv` and return the process exit code.
///
/// `argv[0]` is the program name.
pub fn run_cli<I, T>(argv: I) -> i32
where
    I: IntoIterator<Item = T>,
    T: Into<std::ffi::OsString> + Clone,
{
    let command = Workflow::augment_subcommands(Cli::command());
    match command.try_get_matches_from(argv).and_then(dispatch) {
        Ok(Ok(())) => 0,
        Ok(Err(error)) => {
            eprintln!("holos: {error}");
            1
        }
        Err(error) => {
            let _ = error.print();
            error.exit_code()
        }
    }
}

fn dispatch(mut matches: clap::ArgMatches) -> clap::error::Result<crate::Result<()>> {
    if matches.subcommand_name().is_none() {
        Cli::from_arg_matches_mut(&mut matches).map(compute::run)
    } else {
        Workflow::from_arg_matches_mut(&mut matches).map(run_workflow)
    }
}

fn run_workflow(workflow: Workflow) -> crate::Result<()> {
    match workflow {
        Workflow::Cohomology(cli) => cohomology::run_cohomology(cli),
        Workflow::Circular(cli) => cohomology::run_circular(cli),
        Workflow::MaxVertices(cli) => report_max_vertices(cli),
        Workflow::ListClasses(cli) => super::class_record::list_classes(cli),
        Workflow::PersistentClass(cli) => persistent::run_persistent_class(cli),
        Workflow::PersistentCircular(cli) => persistent::run_persistent_circular(cli),
        Workflow::Bipersistence(cli) => bipersistence::run(cli),
        Workflow::VerifyCollapse(cli) => verify::run_verify(cli),
        Workflow::Explicit(cli) => explicit::run_explicit(cli),
    }
}

fn report_max_vertices(cli: MaxVerticesCli) -> crate::Result<()> {
    let maximum = crate::max_vertices(cli.dim, cli.modulus)?;
    println!("{maximum}");
    Ok(())
}
