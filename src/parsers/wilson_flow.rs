use std::io::{BufRead, BufReader};
use std::path::Path;
use anyhow::Result;
use serde::Serialize;

use crate::{MeasurementParser, ParseOutput, Records, RunMetadata, SkippedLine};
use crate::error::ParseError;
use super::{extract_config_num_from_path, parse_beta_from_path, parse_lattice_size,
            parse_mass_from_path, parse_plaquette};

#[derive(Debug, Clone, Serialize)]
pub struct WfRecord {
    pub config_num: i64,
    pub t: f64,
    #[serde(rename = "E")]
    pub e: f64,
    #[serde(rename = "t2E")]
    pub t2e: f64,
    #[serde(rename = "Esym")]
    pub e_sym: f64,
    #[serde(rename = "t2Esym")]
    pub t2e_sym: f64,
    #[serde(rename = "TC")]
    pub tc: f64,
}

pub struct WilsonFlowParser;

impl MeasurementParser for WilsonFlowParser {
    fn name(&self) -> &'static str {
        "OFFLINE_WF"
    }

    fn parse_file(&self, path: &Path) -> Result<ParseOutput> {
        let file = std::fs::File::open(path)?;
        let reader = BufReader::with_capacity(1 << 20, file);

        let mut records: Vec<WfRecord> = Vec::new();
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
                if metadata.mass.is_none() {
                    metadata.mass = parse_mass_from_path(&line);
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

            if line.starts_with("[MAIN]") && line.contains("WF tmax:") && metadata.wf_tmax.is_none() {
                if let Some(v) = line.split("WF tmax:").nth(1) {
                    metadata.wf_tmax = v.trim().parse().ok();
                }
                continue;
            }

            if line.starts_with("[MAIN]") && line.contains("WF measurement interval dt") && metadata.wf_dt.is_none() {
                if let Some(v) = line.split(':').last() {
                    metadata.wf_dt = v.trim().parse().ok();
                }
                continue;
            }

            if line.starts_with("[MAIN]") && line.contains("WF number of measures:") && metadata.wf_n_measures.is_none() {
                if let Some(v) = line.split("WF number of measures:").nth(1) {
                    metadata.wf_n_measures = v.trim().parse().ok();
                }
                continue;
            }

            if line.starts_with("[MAIN]") && line.contains("WF integrator:") && metadata.wf_integrator.is_none() {
                if let Some(v) = line.split("WF integrator:").nth(1) {
                    metadata.wf_integrator = Some(v.trim().to_string());
                }
                continue;
            }

            // WF data line: [WILSONFLOW][0]WF (t,E,...) = t E t2E Esym t2Esym TC
            if line.starts_with("[WILSONFLOW]") && line.contains("WF ") {
                let cfg = match current_config {
                    Some(n) => n,
                    None => {
                        skipped.push(SkippedLine {
                            line_number: line_num,
                            content: line,
                            reason: "WF data before any 'Configuration from' line".into(),
                        });
                        continue;
                    }
                };
                match parse_wf_line(&line, cfg, line_num) {
                    Ok(rec) => records.push(rec),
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
            records: Records::WilsonFlow(records),
            secondary_records: None,
            skipped_lines: skipped,
        })
    }
}

fn parse_wf_line(line: &str, config_num: i64, line_num: usize) -> Result<WfRecord, ParseError> {
    // Format: [WILSONFLOW][0]WF (t,E,t2*E,Esym,t2*Esym,TC) = t E t2E Esym t2Esym TC
    // After splitting by whitespace, skip the first 3 tokens (tag, header, '=')
    let parts: Vec<&str> = line.split_ascii_whitespace().collect();
    // parts[0] = "[WILSONFLOW][0]WF", parts[1] = "(t,E,...)", parts[2] = "=", parts[3..] = values
    if parts.len() < 9 {
        return Err(ParseError::WrongFieldCount { line: line_num, expected: 9, actual: parts.len() });
    }

    let parse_f = |s: &str| -> Result<f64, ParseError> {
        s.parse::<f64>().map_err(|_| ParseError::FloatParse {
            line: line_num,
            value: s.to_string(),
        })
    };

    Ok(WfRecord {
        config_num,
        t:       parse_f(parts[3])?,
        e:       parse_f(parts[4])?,
        t2e:     parse_f(parts[5])?,
        e_sym:   parse_f(parts[6])?,
        t2e_sym: parse_f(parts[7])?,
        tc:      parse_f(parts[8])?,
    })
}
