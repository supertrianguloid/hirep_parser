use std::io::{BufRead, BufReader};
use std::path::Path;
use anyhow::Result;
use serde::Serialize;

use crate::{MeasurementParser, ParseOutput, Records, RunMetadata, SkippedLine};
use crate::error::ParseError;
use super::{extract_config_num_from_path, parse_beta_from_path, parse_lattice_size, parse_plaquette};

/// All gamma matrix identifiers expected in a SEMWALL measurement block.
pub const KNOWN_GAMMAS: [&str; 34] = [
    "g5", "id", "g0", "g1", "g2", "g3",
    "g0g1", "g0g2", "g0g3", "g0g5", "g5g1", "g5g2", "g5g3",
    "g0g5g1", "g0g5g2", "g0g5g3", "g5_g0g5_re",
    "g5_im", "id_im", "g0_im", "g1_im", "g2_im", "g3_im",
    "g0g1_im", "g0g2_im", "g0g3_im", "g0g5_im",
    "g5g1_im", "g5g2_im", "g5g3_im",
    "g0g5g1_im", "g0g5g2_im", "g0g5g3_im", "g5_g0g5_im",
];

#[derive(Debug, Clone, Serialize)]
pub struct SemwallRecord {
    pub config_num: i64,
    pub mass: f64,
    pub source_type: String,
    pub rep_type: String,
    pub gamma_type: String,
    pub correlator: Vec<f64>,
}

pub struct SemwallParser;

impl MeasurementParser for SemwallParser {
    fn name(&self) -> &'static str {
        "SEMWALL"
    }

    fn parse_file(&self, path: &Path) -> Result<ParseOutput> {
        let file = std::fs::File::open(path)?;
        let reader = BufReader::with_capacity(1 << 20, file);

        let mut records: Vec<SemwallRecord> = Vec::new();
        let mut skipped: Vec<SkippedLine> = Vec::new();
        let mut metadata = RunMetadata::default();
        let mut current_config: Option<i64> = None;

        for (idx, line) in reader.lines().enumerate() {
            let line = line?;
            let line_num = idx + 1;

            if line.contains("Configuration from") {
                current_config = extract_config_num_from_path(&line);
                if metadata.beta.is_none() {
                    metadata.beta = parse_beta_from_path(&line);
                }
                continue;
            }

            if line.starts_with("[IO]") && line.contains("Plaquette=") {
                if let (Some(cfg), Some(p)) = (current_config, parse_plaquette(&line)) {
                    metadata.plaquettes.push((cfg, p));
                }
                continue;
            }

            if line.contains("Global size is") && metadata.lattice_size.is_none() {
                metadata.lattice_size = parse_lattice_size(&line);
                continue;
            }

            if line.contains("Gauge group:") && metadata.gauge_group.is_none() {
                if let Some(g) = line.split("Gauge group:").nth(1) {
                    metadata.gauge_group = Some(g.trim().to_string());
                }
                continue;
            }

            if line.contains("Fermion representation:") && metadata.fermion_representation.is_none() {
                if let Some(v) = line.split("Fermion representation:").nth(1) {
                    metadata.fermion_representation = Some(v.trim().to_string());
                }
                continue;
            }

            if line.starts_with("[BCS]") && line.contains("Gauge field:") && metadata.bc_gauge.is_none() {
                if let Some(v) = line.split("Gauge field:").nth(1) {
                    metadata.bc_gauge = Some(v.trim().to_string());
                }
                continue;
            }

            if line.starts_with("[BCS]") && line.contains("Fermion fields:") && metadata.bc_fermion.is_none() {
                if let Some(v) = line.split("Fermion fields:").nth(1) {
                    metadata.bc_fermion = Some(v.trim().to_string());
                }
                continue;
            }

            if line.starts_with("[CLOVER]") && line.contains("reset to csw =") {
                if let Some(v) = line.split("reset to csw =").nth(1) {
                    if let Ok(csw) = v.trim().parse::<f64>() {
                        metadata.csw_reset_values.push(csw);
                    }
                }
                continue;
            }

            // Data lines start with [MAIN] and contain "conf #"
            if line.starts_with("[MAIN]") && line.contains("conf #") && line.contains("mass=") {
                let cfg = match current_config {
                    Some(n) => n,
                    None => {
                        skipped.push(SkippedLine {
                            line_number: line_num,
                            content: line,
                            reason: "data line encountered before any 'Configuration from' line"
                                .into(),
                        });
                        continue;
                    }
                };
                match parse_data_line(&line, cfg, line_num) {
                    Ok(rec) => {
                        if metadata.mass.is_none() {
                            metadata.mass = Some(rec.mass);
                        }
                        records.push(rec);
                    }
                    Err(e) => skipped.push(SkippedLine {
                        line_number: line_num,
                        content: line,
                        reason: e.to_string(),
                    }),
                }
            }
        }

        Ok(ParseOutput {
            metadata,
            records: Records::Semwall(records),
            secondary_records: None,
            skipped_lines: skipped,
        })
    }
}

pub(super) fn parse_data_line(line: &str, config_num: i64, line_num: usize) -> Result<SemwallRecord, ParseError> {
    // Format: [MAIN][0]conf #N mass=X SOURCE REP gamma= v0 v1 ... vN
    let parts: Vec<&str> = line.split_ascii_whitespace().collect();
    if parts.len() < 7 {
        return Err(ParseError::WrongFieldCount { line: line_num, expected: 7, actual: parts.len() });
    }

    let mass_str = parts[2].strip_prefix("mass=").ok_or(ParseError::MissingField {
        line: line_num,
        field: "mass",
    })?;
    let mass = mass_str.parse::<f64>().map_err(|_| ParseError::FloatParse {
        line: line_num,
        value: mass_str.to_string(),
    })?;

    let source_type = parts[3].to_string();
    let rep_type = parts[4].to_string();
    let gamma_type = parts[5].trim_end_matches('=').to_string();

    let correlator = parts[6..]
        .iter()
        .map(|s| {
            s.parse::<f64>().map_err(|_| ParseError::FloatParse {
                line: line_num,
                value: s.to_string(),
            })
        })
        .collect::<Result<Vec<_>, _>>()?;

    Ok(SemwallRecord { config_num, mass, source_type, rep_type, gamma_type, correlator })
}

/// Return the number of unique configs and records in a parsed output (for tests).
pub fn stats(records: &[SemwallRecord]) -> (usize, usize) {
    let mut configs: Vec<i64> = records.iter().map(|r| r.config_num).collect();
    configs.sort_unstable();
    configs.dedup();
    (configs.len(), records.len())
}
