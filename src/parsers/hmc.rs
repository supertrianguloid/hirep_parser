use std::io::{BufRead, BufReader};
use std::path::Path;
use anyhow::Result;
use serde::Serialize;

use crate::{MeasurementParser, ParseOutput, Records, RunMetadata, SkippedLine};
use crate::parsers::semwall::SemwallRecord;
use super::{parse_plaquette, semwall};

#[derive(Debug, Clone, Serialize)]
pub struct HmcRecord {
    pub config_num: i64,
    pub delta_s: Option<f64>,
    pub exp_neg_delta_s: Option<f64>,
    pub accepted: Option<bool>,
    pub plaquette: Option<f64>,
    /// Fundamental Polyakov loop, real part, directions 0-3
    pub poly_fund_re: [Option<f64>; 4],
    /// Fundamental Polyakov loop, imaginary part, directions 0-3
    pub poly_fund_im: [Option<f64>; 4],
    /// Adjoint Polyakov loop, directions 0-3
    pub poly_adj: [Option<f64>; 4],
}

impl HmcRecord {
    fn new(config_num: i64) -> Self {
        Self {
            config_num,
            delta_s: None,
            exp_neg_delta_s: None,
            accepted: None,
            plaquette: None,
            poly_fund_re: [None; 4],
            poly_fund_im: [None; 4],
            poly_adj: [None; 4],
        }
    }
}

pub struct HmcParser;

impl MeasurementParser for HmcParser {
    fn name(&self) -> &'static str {
        "HMC"
    }

    fn parse_file(&self, path: &Path) -> Result<ParseOutput> {
        let file = std::fs::File::open(path)?;
        let reader = BufReader::with_capacity(1 << 20, file);

        let mut records: Vec<HmcRecord> = Vec::new();
        let mut semwall_records: Vec<SemwallRecord> = Vec::new();
        let mut skipped: Vec<SkippedLine> = Vec::new();
        let mut metadata = RunMetadata::default();

        // Current in-progress record, plus a "pending" pre-trajectory record
        // that collects Polyakov/plaquette lines seen before the first Trajectory marker
        let mut current: Option<HmcRecord> = None;

        // Pending observables measured between trajectories (associated with the
        // config produced by the previous trajectory, emitted as part of that record)
        let mut pending_plaquette: Option<f64> = None;
        let mut pending_poly_fund_re: [Option<f64>; 4] = [None; 4];
        let mut pending_poly_fund_im: [Option<f64>; 4] = [None; 4];
        let mut pending_poly_adj: [Option<f64>; 4] = [None; 4];

        for (idx, line) in reader.lines().enumerate() {
            let line = line?;
            let line_num = idx + 1;

            if line.contains("Global size is") && metadata.lattice_size.is_none() {
                metadata.lattice_size = super::parse_lattice_size(&line);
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

            if line.starts_with("[ACTION]") && line.contains("Monomial") {
                parse_action_line(&line, &mut metadata);
                continue;
            }

            // New trajectory marker → flush previous record and start fresh
            if line.starts_with("[MAIN]") && line.contains("Trajectory #") && line.ends_with("...") {
                if let Some(traj_num) = parse_trajectory_num(&line) {
                    // Flush completed record, applying any pending observables
                    if let Some(mut rec) = current.take() {
                        apply_pending(
                            &mut rec,
                            pending_plaquette.take(),
                            &pending_poly_fund_re,
                            &pending_poly_fund_im,
                            &pending_poly_adj,
                        );
                        pending_poly_fund_re = [None; 4];
                        pending_poly_fund_im = [None; 4];
                        pending_poly_adj = [None; 4];
                        records.push(rec);
                    }
                    current = Some(HmcRecord::new(traj_num));
                } else {
                    skipped.push(SkippedLine {
                        line_number: line_num,
                        content: line,
                        reason: "could not parse trajectory number".into(),
                    });
                }
                continue;
            }

            // HMC decision line: [HMC][10][DeltaS = X][exp(-DS) = Y]
            if line.starts_with("[HMC]") && line.contains("DeltaS") {
                if let Some(rec) = current.as_mut() {
                    if let Some((ds, exp_ds)) = parse_hmc_decision(&line) {
                        rec.delta_s = Some(ds);
                        rec.exp_neg_delta_s = Some(exp_ds);
                    }
                }
                continue;
            }

            // Acceptance line
            if line.starts_with("[HMC]") && line.contains("Configuration") {
                if let Some(rec) = current.as_mut() {
                    if line.contains("accepted") {
                        rec.accepted = Some(true);
                    } else if line.contains("rejected") {
                        rec.accepted = Some(false);
                    }
                }
                continue;
            }

            // Plaquette from IO line (associated with the config loaded before this trajectory)
            if line.starts_with("[IO]") && line.contains("Plaquette=") {
                let p = parse_plaquette(&line);
                if current.is_some() {
                    // After trajectory started, this plaquette belongs to the current run
                    if let Some(rec) = current.as_mut() {
                        if rec.plaquette.is_none() {
                            rec.plaquette = p;
                        }
                    }
                } else {
                    pending_plaquette = p;
                }
                continue;
            }

            // Fundamental Polyakov loop
            if line.starts_with("[FUND_POLYAKOV]") && line.contains("Polyakov direction") {
                if let Some((dir, re, im)) = parse_fund_polyakov(&line) {
                    if let Some(rec) = current.as_mut() {
                        if dir < 4 {
                            rec.poly_fund_re[dir] = Some(re);
                            rec.poly_fund_im[dir] = Some(im);
                        }
                    } else if dir < 4 {
                        pending_poly_fund_re[dir] = Some(re);
                        pending_poly_fund_im[dir] = Some(im);
                    }
                }
                continue;
            }

            // Adjoint Polyakov loop
            if line.starts_with("[ADJ_POLYAKOV]") && line.contains("Polyakov direction") {
                if let Some((dir, val)) = parse_adj_polyakov(&line) {
                    if let Some(rec) = current.as_mut() {
                        if dir < 4 {
                            rec.poly_adj[dir] = Some(val);
                        }
                    } else if dir < 4 {
                        pending_poly_adj[dir] = Some(val);
                    }
                }
                continue;
            }

            // Online semwall measurement (appears after trajectory completion markers)
            // Format: [MAIN][0]conf #N mass=X SOURCE REP gamma= v0 v1 ...
            if line.starts_with("[MAIN]") && line.contains("conf #") && line.contains("mass=") {
                let parts: Vec<&str> = line.split_ascii_whitespace().collect();
                if let Some(cfg) = parts.get(1)
                    .and_then(|s| s.strip_prefix('#'))
                    .and_then(|s| s.parse::<i64>().ok())
                {
                    if let Ok(rec) = semwall::parse_data_line(&line, cfg, line_num) {
                        if metadata.mass.is_none() {
                            metadata.mass = Some(rec.mass);
                        }
                        semwall_records.push(rec);
                    }
                }
                continue;
            }
        }

        // Flush final record
        if let Some(mut rec) = current.take() {
            apply_pending(
                &mut rec,
                pending_plaquette.take(),
                &pending_poly_fund_re,
                &pending_poly_fund_im,
                &pending_poly_adj,
            );
            records.push(rec);
        }

        let secondary = (!semwall_records.is_empty()).then(|| Records::Semwall(semwall_records));
        Ok(ParseOutput {
            metadata,
            records: Records::Hmc(records),
            secondary_records: secondary,
            skipped_lines: skipped,
        })
    }
}

fn apply_pending(
    rec: &mut HmcRecord,
    plaquette: Option<f64>,
    poly_fund_re: &[Option<f64>; 4],
    poly_fund_im: &[Option<f64>; 4],
    poly_adj: &[Option<f64>; 4],
) {
    if rec.plaquette.is_none() {
        rec.plaquette = plaquette;
    }
    for i in 0..4 {
        if rec.poly_fund_re[i].is_none() {
            rec.poly_fund_re[i] = poly_fund_re[i];
        }
        if rec.poly_fund_im[i].is_none() {
            rec.poly_fund_im[i] = poly_fund_im[i];
        }
        if rec.poly_adj[i].is_none() {
            rec.poly_adj[i] = poly_adj[i];
        }
    }
}

fn parse_action_line(line: &str, metadata: &mut crate::RunMetadata) {
    // "[ACTION][10]Monomial N: type = gauge, beta = X" or
    // "[ACTION][10]Monomial N: type = ..., mass = X, mu = Y"
    let body = match line.split("Monomial").nth(1).and_then(|s| s.splitn(2, ':').nth(1)) {
        Some(b) => b,
        None => return,
    };
    for pair in body.split(',') {
        let pair = pair.trim();
        if let Some((key, val)) = pair.split_once('=') {
            let key = key.trim();
            let val = val.trim();
            match key {
                "beta" if metadata.beta.is_none() => {
                    metadata.beta = val.parse().ok();
                }
                "mass" if metadata.mass.is_none() => {
                    metadata.mass = val.parse().ok();
                }
                "mu" if metadata.mu.is_none() => {
                    metadata.mu = val.parse().ok();
                }
                _ => {}
            }
        }
    }
}

fn parse_trajectory_num(line: &str) -> Option<i64> {
    // "[MAIN][0]Trajectory #3126..."
    let parts: Vec<&str> = line.split_ascii_whitespace().collect();
    let raw = parts.get(1)?;
    raw.trim_start_matches('#').trim_end_matches('.').parse().ok()
}

fn parse_hmc_decision(line: &str) -> Option<(f64, f64)> {
    // "[HMC][10][DeltaS = -3.74e-03][exp(-DS) = 1.00e+00]"
    let ds_start = line.find("[DeltaS = ")? + "[DeltaS = ".len();
    let ds_end = ds_start + line[ds_start..].find(']')?;
    let delta_s: f64 = line[ds_start..ds_end].parse().ok()?;

    let exp_start = line.find("[exp(-DS) = ")? + "[exp(-DS) = ".len();
    let exp_end = exp_start + line[exp_start..].find(']')?;
    let exp_neg_ds: f64 = line[exp_start..exp_end].parse().ok()?;

    Some((delta_s, exp_neg_ds))
}

fn parse_fund_polyakov(line: &str) -> Option<(usize, f64, f64)> {
    // "[FUND_POLYAKOV][0]Polyakov direction N = re im"
    let parts: Vec<&str> = line.split_ascii_whitespace().collect();
    let dir: usize = parts.get(2)?.parse().ok()?;
    let re: f64 = parts.get(4)?.parse().ok()?;
    let im: f64 = parts.get(5)?.parse().ok()?;
    Some((dir, re, im))
}

fn parse_adj_polyakov(line: &str) -> Option<(usize, f64)> {
    // "[ADJ_POLYAKOV][0]Polyakov direction N = val"
    let parts: Vec<&str> = line.split_ascii_whitespace().collect();
    let dir: usize = parts.get(2)?.parse().ok()?;
    let val: f64 = parts.get(4)?.parse().ok()?;
    Some((dir, val))
}
