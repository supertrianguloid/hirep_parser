use std::path::Path;
use std::fs;
use std::io::BufWriter;
use std::collections::{BTreeMap, HashMap, HashSet};
use anyhow::{Context, Result};
use serde::Serialize;

use crate::{MeasurementParser, ParseOutput, Records};
use crate::metadata::RunMetadata;
use crate::parsers::semwall::SemwallRecord;
use crate::parsers::wilson_flow::WfRecord;
use crate::parsers::eigenvalues::EigRecord;

/// Write all measurement records into `output_dir` as JSON files.
///
/// - Semwall: one file per gamma (`g5.json`, …), each an array of arrays `[n_configs][n_timeslices]`.
/// - Wilson flow: one file per observable (`E.json`, `t2E.json`, …), each `[n_configs][n_tsteps]`.
/// - Eigenvalues: `minimum_eigenvalue.json` and `maximum_eigenvalue.json`, flat scalar arrays.
/// - HMC: single JSON file of records.
/// - `metadata.json`: one entry per measurement type, including config lists and axis values.
///
/// Structured writes fail if data is not uniform (missing gammas/eigenvalues, inconsistent
/// t-step counts), guaranteeing clean output.
pub fn write_json_dir(
    outputs: &[(Box<dyn MeasurementParser>, ParseOutput)],
    output_dir: &Path,
) -> Result<()> {
    fs::create_dir_all(output_dir)
        .with_context(|| format!("creating output directory '{}'", output_dir.display()))?;

    let mut semwall_written = false;
    let mut meta_entries: Vec<serde_json::Value> = Vec::new();

    // --- Primary outputs ---
    for (parser, output) in outputs {
        match &output.records {
            Records::Semwall(recs) => {
                let sw = write_semwall_by_gamma(recs, output_dir)
                    .with_context(|| format!("writing semwall output for '{}'", parser.name()))?;
                meta_entries.push(semwall_metadata_entry(&output.metadata, &sw, parser.name())?);
                semwall_written = true;
            }
            Records::WilsonFlow(recs) => {
                let wf = write_wilson_flow(recs, output_dir)
                    .with_context(|| format!("writing Wilson flow output for '{}'", parser.name()))?;
                meta_entries.push(wf_metadata_entry(&output.metadata, &wf, parser.name())?);
            }
            Records::Eigenvalues(recs) => {
                let eig = write_eigenvalues(recs, output_dir)
                    .with_context(|| format!("writing eigenvalue output for '{}'", parser.name()))?;
                meta_entries.push(eig_metadata_entry(&output.metadata, &eig, parser.name())?);
            }
            Records::Hmc(recs) => {
                let stem = parser.name().to_lowercase().replace(' ', "_");
                let dest = output_dir.join(format!("{stem}.json"));
                let n = serialize_to_file(recs, &dest)
                    .with_context(|| format!("writing '{}'", dest.display()))?;
                eprintln!("  wrote {n} records → {}", dest.display());
                meta_entries.push(metadata_entry(&output.metadata, parser.name())?);
            }
        }
    }

    // --- Secondary outputs (e.g. online semwall embedded in HMC files) ---
    for (parser, output) in outputs {
        let Some(secondary) = &output.secondary_records else { continue };
        if let Records::Semwall(recs) = secondary {
            if semwall_written {
                eprintln!(
                    "  (online semwall from '{}' superseded by dedicated file)",
                    parser.name()
                );
            } else {
                let sw = write_semwall_by_gamma(recs, output_dir)
                    .with_context(|| format!("writing online semwall from '{}'", parser.name()))?;
                meta_entries.push(semwall_metadata_entry(&output.metadata, &sw, "SEMWALL")?);
            }
        }
    }

    // --- metadata.json ---
    if !meta_entries.is_empty() {
        let meta_dest = output_dir.join("metadata.json");
        let file = fs::File::create(&meta_dest)
            .with_context(|| format!("creating '{}'", meta_dest.display()))?;
        serde_json::to_writer_pretty(BufWriter::new(file), &meta_entries)
            .with_context(|| format!("writing '{}'", meta_dest.display()))?;
        eprintln!("  wrote {} entry/entries → {}", meta_entries.len(), meta_dest.display());
    }

    Ok(())
}

// ---------------------------------------------------------------------------
// Semwall
// ---------------------------------------------------------------------------

struct SemwallOutputMeta {
    config_nums: Vec<i64>,
    gammas: Vec<String>,
    n_timeslices: usize,
    mass: f64,
    source_type: String,
    rep_type: String,
}

fn write_semwall_by_gamma(records: &[SemwallRecord], output_dir: &Path) -> Result<SemwallOutputMeta> {
    if records.is_empty() {
        anyhow::bail!("no semwall records to write");
    }

    let mut by_config: BTreeMap<i64, HashMap<&str, &SemwallRecord>> = BTreeMap::new();
    for rec in records {
        by_config
            .entry(rec.config_num)
            .or_default()
            .insert(rec.gamma_type.as_str(), rec);
    }

    let config_nums: Vec<i64> = by_config.keys().copied().collect();

    let first_gamma_map = by_config.values().next().unwrap();
    let mut gammas: Vec<&str> = first_gamma_map.keys().copied().collect();
    gammas.sort_unstable();
    let expected_gammas: HashSet<&str> = gammas.iter().copied().collect();

    let first_rec = first_gamma_map.values().next().unwrap();
    let n_timeslices = first_rec.correlator.len();
    let mass = first_rec.mass;
    let source_type = first_rec.source_type.clone();
    let rep_type = first_rec.rep_type.clone();

    for (&cfg, gamma_map) in &by_config {
        let found: HashSet<&str> = gamma_map.keys().copied().collect();
        if found != expected_gammas {
            let missing: Vec<&str> = expected_gammas.difference(&found).copied().collect();
            anyhow::bail!("config {cfg}: missing gamma(s) {:?} — cannot write uniform output", missing);
        }
        for (&gamma, rec) in gamma_map {
            if rec.correlator.len() != n_timeslices {
                anyhow::bail!(
                    "config {cfg} gamma {gamma}: {} timeslices, expected {n_timeslices}",
                    rec.correlator.len()
                );
            }
        }
    }

    for &gamma in &gammas {
        let dest = output_dir.join(format!("{gamma}.json"));
        let arrays: Vec<&[f64]> = config_nums
            .iter()
            .map(|&cfg| by_config[&cfg][gamma].correlator.as_slice())
            .collect();
        let file = fs::File::create(&dest)
            .with_context(|| format!("creating '{}'", dest.display()))?;
        serde_json::to_writer(BufWriter::new(file), &arrays)
            .with_context(|| format!("writing '{}'", dest.display()))?;
        eprintln!("  wrote {}×{} → {}", config_nums.len(), n_timeslices, dest.display());
    }

    Ok(SemwallOutputMeta {
        config_nums,
        gammas: gammas.iter().map(|s| s.to_string()).collect(),
        n_timeslices,
        mass,
        source_type,
        rep_type,
    })
}

fn semwall_metadata_entry(
    run_meta: &RunMetadata,
    sw: &SemwallOutputMeta,
    measurement_type: &str,
) -> Result<serde_json::Value> {
    let mut obj = serde_json::to_value(MetadataEntry {
        measurement_type,
        metadata: run_meta,
        clover_csw: run_meta.clover_csw(),
    })?;
    let map = obj.as_object_mut().unwrap();
    map.insert("config_nums".into(), serde_json::to_value(&sw.config_nums)?);
    map.insert("gammas".into(), serde_json::to_value(&sw.gammas)?);
    map.insert("n_timeslices".into(), sw.n_timeslices.into());
    map.insert("mass".into(), sw.mass.into());
    map.insert("source_type".into(), sw.source_type.clone().into());
    map.insert("rep_type".into(), sw.rep_type.clone().into());
    Ok(obj)
}

// ---------------------------------------------------------------------------
// Wilson flow
// ---------------------------------------------------------------------------

struct WfOutputMeta {
    config_nums: Vec<i64>,
    t_values: Vec<f64>,
}

/// Write one file per Wilson flow observable.
/// Each file is an array of arrays: `[n_configs][n_tsteps]`, configs in config_num order.
/// Fails if t-step counts or t-values are not identical across all configs.
fn write_wilson_flow(records: &[WfRecord], output_dir: &Path) -> Result<WfOutputMeta> {
    if records.is_empty() {
        anyhow::bail!("no Wilson flow records to write");
    }

    // Group by config_num, preserving file order within each config
    let mut by_config: BTreeMap<i64, Vec<&WfRecord>> = BTreeMap::new();
    for rec in records {
        by_config.entry(rec.config_num).or_default().push(rec);
    }

    let config_nums: Vec<i64> = by_config.keys().copied().collect();
    let t_values: Vec<f64> = by_config.values().next().unwrap().iter().map(|r| r.t).collect();
    let n_tsteps = t_values.len();

    // Validate: every config must have the same t-steps
    for (&cfg, recs) in &by_config {
        if recs.len() != n_tsteps {
            anyhow::bail!(
                "config {cfg}: {} t-steps, expected {n_tsteps} — run validate() before writing",
                recs.len()
            );
        }
        for (i, (rec, &expected_t)) in recs.iter().zip(t_values.iter()).enumerate() {
            if (rec.t - expected_t).abs() > 1e-12 {
                anyhow::bail!(
                    "config {cfg}: t[{i}] = {}, expected {expected_t} — t-values not uniform across configs",
                    rec.t
                );
            }
        }
    }

    type Getter = fn(&WfRecord) -> f64;
    let observables: &[(&str, Getter)] = &[
        ("E",      |r| r.e),
        ("t2E",    |r| r.t2e),
        ("Esym",   |r| r.e_sym),
        ("t2Esym", |r| r.t2e_sym),
        ("TC",     |r| r.tc),
    ];

    for &(name, getter) in observables {
        let dest = output_dir.join(format!("{name}.json"));
        let arrays: Vec<Vec<f64>> = config_nums
            .iter()
            .map(|&cfg| by_config[&cfg].iter().map(|r| getter(r)).collect())
            .collect();
        let file = fs::File::create(&dest)
            .with_context(|| format!("creating '{}'", dest.display()))?;
        serde_json::to_writer(BufWriter::new(file), &arrays)
            .with_context(|| format!("writing '{}'", dest.display()))?;
        eprintln!("  wrote {}×{} → {}", config_nums.len(), n_tsteps, dest.display());
    }

    Ok(WfOutputMeta { config_nums, t_values })
}

fn wf_metadata_entry(
    run_meta: &RunMetadata,
    wf: &WfOutputMeta,
    measurement_type: &str,
) -> Result<serde_json::Value> {
    let mut obj = serde_json::to_value(MetadataEntry {
        measurement_type,
        metadata: run_meta,
        clover_csw: run_meta.clover_csw(),
    })?;
    let map = obj.as_object_mut().unwrap();
    map.insert("config_nums".into(), serde_json::to_value(&wf.config_nums)?);
    map.insert("t_values".into(), serde_json::to_value(&wf.t_values)?);
    map.insert("n_tsteps".into(), wf.t_values.len().into());
    Ok(obj)
}

// ---------------------------------------------------------------------------
// Eigenvalues
// ---------------------------------------------------------------------------

struct EigOutputMeta {
    config_nums: Vec<i64>,
}

fn write_eigenvalues(records: &[EigRecord], output_dir: &Path) -> Result<EigOutputMeta> {
    if records.is_empty() {
        anyhow::bail!("no eigenvalue records to write");
    }

    let mut sorted: Vec<&EigRecord> = records.iter().collect();
    sorted.sort_by_key(|r| r.config_num);

    for rec in &sorted {
        if rec.min_eigval.is_none() {
            anyhow::bail!("config {}: missing minimum eigenvalue", rec.config_num);
        }
        if rec.max_eigval.is_none() {
            anyhow::bail!("config {}: missing maximum eigenvalue", rec.config_num);
        }
    }

    let config_nums: Vec<i64> = sorted.iter().map(|r| r.config_num).collect();
    let min_vals: Vec<f64> = sorted.iter().map(|r| r.min_eigval.unwrap()).collect();
    let max_vals: Vec<f64> = sorted.iter().map(|r| r.max_eigval.unwrap()).collect();

    let min_dest = output_dir.join("minimum_eigenvalue.json");
    let file = fs::File::create(&min_dest)
        .with_context(|| format!("creating '{}'", min_dest.display()))?;
    serde_json::to_writer(BufWriter::new(file), &min_vals)
        .with_context(|| format!("writing '{}'", min_dest.display()))?;
    eprintln!("  wrote {} values → {}", min_vals.len(), min_dest.display());

    let max_dest = output_dir.join("maximum_eigenvalue.json");
    let file = fs::File::create(&max_dest)
        .with_context(|| format!("creating '{}'", max_dest.display()))?;
    serde_json::to_writer(BufWriter::new(file), &max_vals)
        .with_context(|| format!("writing '{}'", max_dest.display()))?;
    eprintln!("  wrote {} values → {}", max_vals.len(), max_dest.display());

    Ok(EigOutputMeta { config_nums })
}

fn eig_metadata_entry(
    run_meta: &RunMetadata,
    eig: &EigOutputMeta,
    measurement_type: &str,
) -> Result<serde_json::Value> {
    let mut obj = serde_json::to_value(MetadataEntry {
        measurement_type,
        metadata: run_meta,
        clover_csw: run_meta.clover_csw(),
    })?;
    obj.as_object_mut().unwrap()
        .insert("config_nums".into(), serde_json::to_value(&eig.config_nums)?);
    Ok(obj)
}

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

fn serialize_to_file<T: Serialize>(records: &[T], path: &Path) -> Result<usize> {
    let file = fs::File::create(path)
        .with_context(|| format!("creating '{}'", path.display()))?;
    serde_json::to_writer(BufWriter::new(file), records)
        .with_context(|| format!("serializing to '{}'", path.display()))?;
    Ok(records.len())
}

#[derive(Serialize)]
struct MetadataEntry<'a> {
    measurement_type: &'a str,
    #[serde(flatten)]
    metadata: &'a RunMetadata,
    clover_csw: Option<f64>,
}

fn metadata_entry(metadata: &RunMetadata, measurement_type: &str) -> Result<serde_json::Value> {
    serde_json::to_value(MetadataEntry {
        measurement_type,
        metadata,
        clover_csw: metadata.clover_csw(),
    }).map_err(Into::into)
}
