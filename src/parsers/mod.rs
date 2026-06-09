pub mod eigenvalues;
pub mod hmc;
pub mod semwall;
pub mod wilson_flow;

use std::io::{BufRead, BufReader};
use std::path::Path;
use anyhow::{bail, Result};

use crate::MeasurementParser;

/// Extract config number N from a "Configuration from .../cnfg/...nN" line.
/// The config number is the run of digits following the last 'n' in the final
/// whitespace-delimited token (the file path).
pub fn extract_config_num_from_path(line: &str) -> Option<i64> {
    let path = line.split_ascii_whitespace().last()?;
    let n_pos = path.rfind('n')?;
    let suffix = &path[n_pos + 1..];
    if !suffix.is_empty() && suffix.chars().all(|c| c.is_ascii_digit()) {
        suffix.parse().ok()
    } else {
        None
    }
}

/// Parse a `Plaquette=X` value from an IO log line.
pub fn parse_plaquette(line: &str) -> Option<f64> {
    let token = line.split_ascii_whitespace()
        .find(|s| s.starts_with("Plaquette="))?;
    token.strip_prefix("Plaquette=")?.parse().ok()
}

/// Parse the lattice geometry from a "Global size is TxXxYxZ" line.
pub fn parse_lattice_size(line: &str) -> Option<[u32; 4]> {
    let size_str = line.split("Global size is ").nth(1)?.trim();
    let dims: Vec<u32> = size_str.split('x').filter_map(|s| s.parse().ok()).collect();
    (dims.len() == 4).then(|| [dims[0], dims[1], dims[2], dims[3]])
}

/// Parse beta from a config path like ".../b2.400000m0.280000n1000".
pub fn parse_beta_from_path(line: &str) -> Option<f64> {
    let path = line.split_ascii_whitespace().last()?;
    let bytes = path.as_bytes();
    for i in 0..bytes.len().saturating_sub(1) {
        if bytes[i] == b'b' && bytes[i + 1].is_ascii_digit() {
            let rest = &path[i + 1..];
            let end = rest.find(|c: char| !c.is_ascii_digit() && c != '.').unwrap_or(rest.len());
            return rest[..end].parse().ok();
        }
    }
    None
}

/// Parse mass from a config path — HiRep encodes absolute value after 'm', we negate it.
pub fn parse_mass_from_path(line: &str) -> Option<f64> {
    let path = line.split_ascii_whitespace().last()?;
    let bytes = path.as_bytes();
    for i in 0..bytes.len().saturating_sub(1) {
        if bytes[i] == b'm' && bytes[i + 1].is_ascii_digit() {
            let rest = &path[i + 1..];
            let end = rest.find(|c: char| !c.is_ascii_digit() && c != '.').unwrap_or(rest.len());
            return rest[..end].parse::<f64>().ok().map(|v| -v);
        }
    }
    None
}

/// Auto-detect the parser for a file by peeking at its first lines.
/// New parsers are registered here.
pub fn detect_parser(path: &Path) -> Result<Box<dyn MeasurementParser>> {
    let file = std::fs::File::open(path)?;
    let reader = BufReader::new(file);
    for line in reader.lines().take(200) {
        let line = line?;
        if line.contains("DEFAULT_SEMWALL") || line.contains("Spin Explicit Method") {
            return Ok(Box::new(semwall::SemwallParser));
        }
        if line.contains("WF integrator:") || line.starts_with("[WILSONFLOW]") {
            return Ok(Box::new(wilson_flow::WilsonFlowParser));
        }
        if line.starts_with("[LOWEIG]") || line.starts_with("[EVLIMIT]") {
            return Ok(Box::new(eigenvalues::EigvalParser));
        }
        if line.contains("[GHMC]") || line.contains("[HMC]") {
            return Ok(Box::new(hmc::HmcParser));
        }
    }
    bail!("Could not auto-detect file type for '{}'", path.display())
}
