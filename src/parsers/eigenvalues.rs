use std::io::{BufRead, BufReader};
use std::path::Path;
use anyhow::Result;
use serde::Serialize;

use crate::{MeasurementParser, ParseOutput, Records, RunMetadata};
use super::{extract_config_num_from_path, parse_beta_from_path, parse_lattice_size, parse_plaquette};

#[derive(Debug, Clone, Serialize)]
pub struct EigRecord {
    pub config_num: i64,
    pub min_eigval: Option<f64>,
    pub max_eigval: Option<f64>,
}

impl EigRecord {
    fn new(config_num: i64) -> Self {
        Self { config_num, min_eigval: None, max_eigval: None }
    }
}

pub struct EigvalParser;

impl MeasurementParser for EigvalParser {
    fn name(&self) -> &'static str {
        "EIGENVALUES"
    }

    fn parse_file(&self, path: &Path) -> Result<ParseOutput> {
        let file = std::fs::File::open(path)?;
        let reader = BufReader::with_capacity(1 << 20, file);

        let mut records: Vec<EigRecord> = Vec::new();
        let mut metadata = RunMetadata::default();
        let mut current: Option<EigRecord> = None;

        for (_idx, line) in reader.lines().enumerate() {
            let line = line?;

            // Matches "Configuration from /path" and "Configuration N from /path"
            if line.contains("Configuration") && line.contains(" from ") && !line.contains("list from") {
                if let Some(cfg) = extract_config_num_from_path(&line) {
                    if let Some(rec) = current.take() {
                        records.push(rec);
                    }
                    if metadata.beta.is_none() {
                        metadata.beta = parse_beta_from_path(&line);
                    }
                    current = Some(EigRecord::new(cfg));
                }
                continue;
            }

            if line.starts_with("[IO]") && line.contains("Plaquette=") {
                if let (Some(cfg), Some(p)) = (current.as_ref().map(|r| r.config_num), parse_plaquette(&line)) {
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

            // Max eigenvalue from EVLIMIT: "[EVLIMIT][10]max_eigval = X [MVM = N]"
            if line.starts_with("[EVLIMIT]") && line.contains("max_eigval") {
                if let Some(rec) = current.as_mut() {
                    let parts: Vec<&str> = line.split_ascii_whitespace().collect();
                    if let Some(val) = parts.get(2).and_then(|s| s.parse::<f64>().ok()) {
                        rec.max_eigval = Some(val);
                    }
                }
                continue;
            }

            // Min eigenvalue from LOWEIG: "[LOWEIG][0]Eig 0 = X"
            if line.starts_with("[LOWEIG]") {
                if let Some(rec) = current.as_mut() {
                    let parts: Vec<&str> = line.split_ascii_whitespace().collect();
                    // Only take Eig index 0 (the smallest eigenvalue)
                    if parts.get(1) == Some(&"0") {
                        if let Some(val) = parts.get(3).and_then(|s| s.parse::<f64>().ok()) {
                            rec.min_eigval = Some(val);
                        }
                    }
                }
                continue;
            }
        }

        if let Some(rec) = current.take() {
            records.push(rec);
        }

        Ok(ParseOutput {
            metadata,
            records: Records::Eigenvalues(records),
            secondary_records: None,
            skipped_lines: vec![],
        })
    }
}
