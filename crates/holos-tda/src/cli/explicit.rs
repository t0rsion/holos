use crate::{CertificateError, CertificateLimits, ExplicitReductionCertificate, ScalarGrade};

use super::args::ExplicitCli;
use super::compute::write_cli_diagram;
use super::input::{data_lines, invalid_input, read_bounded_artifact};
use super::output::{validate_output_paths, write_via_temporary};

pub(super) fn run_explicit(cli: ExplicitCli) -> crate::Result<()> {
    let limits = CertificateLimits::default();
    if cli.dim > limits.max_dimension {
        return Err(invalid_input(format!(
            "--dim exceeds the explicit certificate limit of {}",
            limits.max_dimension
        )));
    }
    crate::solver::validate_modulus(cli.modulus)?;
    validate_output_paths(
        "explicit persistence",
        [cli.input.as_path()],
        &[("certificate", Some(&cli.artifact))],
    )?;
    let certificate = read_simplices(&cli, limits)?;
    let proof = certificate.encode(limits)?;
    write_via_temporary(&cli.artifact, &proof)?;
    write_cli_diagram(certificate.diagram(), cli.output, cli.dim)
}

fn read_simplices(
    cli: &ExplicitCli,
    limits: CertificateLimits,
) -> crate::Result<ExplicitReductionCertificate> {
    let input = read_bounded_artifact(&cli.input, limits.max_bytes, "explicit complex")?;
    let path = cli.input.display();
    let text =
        std::str::from_utf8(&input).map_err(|error| invalid_input(format!("{path}: {error}")))?;
    let rows = data_lines(text).map(|(line, data)| {
        parse_simplex(data)
            .map_err(|message| CertificateError::new(format!("{path}:{line}: {message}")))
    });
    ExplicitReductionCertificate::from_rows(rows, cli.dim, cli.modulus, limits)
        .map_err(invalid_input)
}

fn parse_simplex(data: &str) -> Result<(Vec<usize>, f64), &'static str> {
    let mut fields = data.split_whitespace();
    let grade = fields
        .next()
        .and_then(|token| token.parse().ok())
        .and_then(|value| ScalarGrade::new(value).ok())
        .ok_or("expected a finite nonnegative grade")?;
    let mut vertices = Vec::new();
    for field in fields {
        if vertices.len() == usize::BITS as usize {
            return Err("the simplex has too many faces to store");
        }
        if !field.bytes().all(|byte| byte.is_ascii_digit()) {
            return Err("expected an unsigned vertex label");
        }
        vertices.push(field.parse().map_err(|_| "vertex label is too large")?);
    }
    if vertices.is_empty() {
        return Err("expected a grade followed by vertex labels");
    }
    Ok((vertices, grade.value()))
}
