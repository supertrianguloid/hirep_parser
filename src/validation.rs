use std::collections::{BTreeMap, HashSet};

use crate::parsers::semwall::{SemwallRecord, KNOWN_GAMMAS};
use crate::parsers::wilson_flow::WfRecord;
use crate::parsers::hmc::HmcRecord;
use crate::parsers::eigenvalues::EigRecord;
use crate::{ParseOutput, Records, RunMetadata, SkippedLine};

#[derive(Debug, Clone)]
pub struct ValidationReport {
    pub total_configs: usize,
    pub total_records: usize,
    pub errors: Vec<ValidationError>,
    pub warnings: Vec<ValidationWarning>,
}

impl ValidationReport {
    pub fn is_valid(&self) -> bool {
        self.errors.is_empty()
    }

    fn new(total_configs: usize, total_records: usize) -> Self {
        Self { total_configs, total_records, errors: vec![], warnings: vec![] }
    }
}

#[derive(Debug, Clone)]
pub enum ValidationError {
    MissingConfigs {
        gap_start: i64,
        gap_end: i64,
        missing: Vec<i64>,
    },
    IncompleteBlock {
        config: i64,
        found: usize,
        expected: usize,
    },
    DuplicateConfig(i64),
    ParseFailure {
        line: usize,
        reason: String,
    },
    WrongCorrelatorLength {
        config: i64,
        gamma: String,
        found: usize,
        expected: usize,
    },
    InconsistentMass {
        config: i64,
        gamma: String,
        found: f64,
        expected: f64,
    },
    InconsistentCsw {
        first: f64,
        conflicting: f64,
    },
    RunParameterMismatch {
        field: &'static str,
        type_a: String,
        value_a: String,
        type_b: String,
        value_b: String,
    },
}

#[derive(Debug, Clone)]
pub enum ValidationWarning {
    /// Some WF configs had more t-steps than the minimum; those extra steps were removed.
    WilsonFlowTrimmed {
        config: i64,
        original_count: usize,
        trimmed_to: usize,
    },
    /// A config is missing its minimum or maximum eigenvalue.
    MissingEigenvalue {
        config: i64,
        which: &'static str,
    },
    /// Config sets across two parsed files do not match.
    CrossFileConfigMismatch {
        type_a: String,
        type_b: String,
        only_in_a: usize,
        only_in_b: usize,
    },
}

impl std::fmt::Display for ValidationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::MissingConfigs { gap_start, gap_end, missing } => {
                write!(f, "missing {} config(s) between {} and {} ({:?})",
                    missing.len(), gap_start, gap_end, missing)
            }
            Self::IncompleteBlock { config, found, expected } => {
                write!(f, "config {config}: incomplete block ({found}/{expected} measurements)")
            }
            Self::DuplicateConfig(n) => write!(f, "config {n} appears more than once"),
            Self::ParseFailure { line, reason } => {
                write!(f, "line {line}: parse failure — {reason}")
            }
            Self::WrongCorrelatorLength { config, gamma, found, expected } => {
                write!(f, "config {config} {gamma}: correlator length {found}, expected {expected}")
            }
            Self::InconsistentMass { config, gamma, found, expected } => {
                write!(f, "config {config} {gamma}: mass {found} differs from expected {expected}")
            }
            Self::InconsistentCsw { first, conflicting } => {
                write!(f, "cSW inconsistent: first value {first}, conflicting value {conflicting}")
            }
            Self::RunParameterMismatch { field, type_a, value_a, type_b, value_b } => {
                write!(f, "run parameter '{field}' differs: {type_a}={value_a}, {type_b}={value_b}")
            }
        }
    }
}

impl std::fmt::Display for ValidationWarning {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::WilsonFlowTrimmed { config, original_count, trimmed_to } => {
                write!(f, "config {config}: trimmed WF from {original_count} to {trimmed_to} t-steps")
            }
            Self::MissingEigenvalue { config, which } => {
                write!(f, "config {config}: missing {which} eigenvalue")
            }
            Self::CrossFileConfigMismatch { type_a, type_b, only_in_a, only_in_b } => {
                write!(f, "{type_a} vs {type_b}: {only_in_a} config(s) only in {type_a}, \
                           {only_in_b} config(s) only in {type_b}")
            }
        }
    }
}

/// Validate the secondary records in a `ParseOutput` (e.g. online semwall from an HMC file).
/// Returns `None` if there are no secondary records or the type is not validatable.
pub fn validate_secondary(output: &ParseOutput) -> Option<ValidationReport> {
    let secondary = output.secondary_records.as_ref()?;
    match secondary {
        Records::Semwall(records) => Some(validate_semwall(records, &[], &output.metadata)),
        _ => None,
    }
}

/// Validate a `ParseOutput`, potentially mutating records (e.g. WF trimming).
/// Returns a report summarising all errors and warnings found.
pub fn validate(output: &mut ParseOutput) -> ValidationReport {
    let meta = output.metadata.clone();
    let skipped = output.skipped_lines.clone();
    match &mut output.records {
        Records::Semwall(records) => validate_semwall(records, &skipped, &meta),
        Records::WilsonFlow(records) => validate_wf(records, &skipped, &meta),
        Records::Hmc(records) => validate_hmc(records, &skipped, &meta),
        Records::Eigenvalues(records) => validate_eig(records, &skipped, &meta),
    }
}

// ---------------------------------------------------------------------------
// SEMWALL validation
// ---------------------------------------------------------------------------

fn check_csw_consistency(meta: &RunMetadata, report: &mut ValidationReport) {
    let mut v = meta.csw_reset_values.clone();
    v.sort_by(f64::total_cmp);
    v.dedup();
    if v.len() > 1 {
        report.errors.push(ValidationError::InconsistentCsw {
            first: v[0],
            conflicting: v[1],
        });
    }
}

fn validate_semwall(records: &[SemwallRecord], skipped: &[SkippedLine], meta: &RunMetadata) -> ValidationReport {
    let expected_gammas: HashSet<&str> = KNOWN_GAMMAS.iter().copied().collect();
    let expected_count = KNOWN_GAMMAS.len();
    let correlator_len = records.first().map_or(0, |r| r.correlator.len());

    // Group records by config number
    let mut by_config: BTreeMap<i64, Vec<&SemwallRecord>> = BTreeMap::new();
    for rec in records {
        by_config.entry(rec.config_num).or_default().push(rec);
    }

    let config_nums: Vec<i64> = by_config.keys().copied().collect();
    let total_configs = config_nums.len();
    let total_records = records.len();

    let mut report = ValidationReport::new(total_configs, total_records);

    check_csw_consistency(meta, &mut report);

    // Skipped lines → parse failures
    for sl in skipped {
        report.errors.push(ValidationError::ParseFailure {
            line: sl.line_number,
            reason: sl.reason.clone(),
        });
    }

    // Check for gaps and duplicates in config sequence
    check_gaps(&config_nums, &mut report);

    // Per-config block checks
    for (&cfg, recs) in &by_config {
        let found_gammas: HashSet<&str> = recs.iter().map(|r| r.gamma_type.as_str()).collect();

        // Duplicates: more records than unique gamma types
        if recs.len() > found_gammas.len() {
            report.errors.push(ValidationError::DuplicateConfig(cfg));
        }

        // Incomplete block
        if found_gammas.len() < expected_count || !found_gammas.is_superset(&expected_gammas) {
            report.errors.push(ValidationError::IncompleteBlock {
                config: cfg,
                found: found_gammas.len(),
                expected: expected_count,
            });
        }

        // Correlator length
        if correlator_len > 0 {
            for rec in recs {
                if rec.correlator.len() != correlator_len {
                    report.errors.push(ValidationError::WrongCorrelatorLength {
                        config: cfg,
                        gamma: rec.gamma_type.clone(),
                        found: rec.correlator.len(),
                        expected: correlator_len,
                    });
                }
            }
        }
    }

    // Mass must be the same on every record
    if let Some(expected_mass) = meta.mass {
        for rec in records {
            if (rec.mass - expected_mass).abs() > 1e-9 {
                report.errors.push(ValidationError::InconsistentMass {
                    config: rec.config_num,
                    gamma: rec.gamma_type.clone(),
                    found: rec.mass,
                    expected: expected_mass,
                });
            }
        }
    }

    report
}

// ---------------------------------------------------------------------------
// Wilson Flow validation (includes trimming)
// ---------------------------------------------------------------------------

fn validate_wf(records: &mut Vec<WfRecord>, skipped: &[SkippedLine], meta: &RunMetadata) -> ValidationReport {
    // Group record indices by config
    let mut by_config: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
    for (i, rec) in records.iter().enumerate() {
        by_config.entry(rec.config_num).or_default().push(i);
    }

    let config_nums: Vec<i64> = by_config.keys().copied().collect();
    let total_configs = config_nums.len();

    let mut report = ValidationReport::new(total_configs, records.len());

    check_csw_consistency(meta, &mut report);

    for sl in skipped {
        report.errors.push(ValidationError::ParseFailure {
            line: sl.line_number,
            reason: sl.reason.clone(),
        });
    }

    check_gaps(&config_nums, &mut report);

    // Find the minimum t-step count across all configs
    let counts: Vec<usize> = by_config.values().map(|v| v.len()).collect();
    let Some(&min_count) = counts.iter().min() else {
        return report;
    };

    // Collect indices to drop (excess rows from configs with more than min_count steps)
    let mut drop_indices: HashSet<usize> = HashSet::new();
    for (&cfg, indices) in &by_config {
        if indices.len() > min_count {
            report.warnings.push(ValidationWarning::WilsonFlowTrimmed {
                config: cfg,
                original_count: indices.len(),
                trimmed_to: min_count,
            });
            // Mark the trailing excess indices for removal
            for &idx in &indices[min_count..] {
                drop_indices.insert(idx);
            }
        }
    }

    // Remove excess rows in a single pass (preserve order)
    if !drop_indices.is_empty() {
        let mut i = 0usize;
        records.retain(|_| {
            let keep = !drop_indices.contains(&i);
            i += 1;
            keep
        });
    }

    report.total_records = records.len();
    report
}

// ---------------------------------------------------------------------------
// HMC validation
// ---------------------------------------------------------------------------

fn validate_hmc(records: &[HmcRecord], skipped: &[SkippedLine], meta: &RunMetadata) -> ValidationReport {
    let mut by_config: BTreeMap<i64, usize> = BTreeMap::new();
    for rec in records {
        *by_config.entry(rec.config_num).or_default() += 1;
    }

    let config_nums: Vec<i64> = by_config.keys().copied().collect();
    let total_configs = config_nums.len();
    let total_records = records.len();

    let mut report = ValidationReport::new(total_configs, total_records);

    check_csw_consistency(meta, &mut report);

    for sl in skipped {
        report.errors.push(ValidationError::ParseFailure {
            line: sl.line_number,
            reason: sl.reason.clone(),
        });
    }

    check_gaps(&config_nums, &mut report);

    for (&cfg, &count) in &by_config {
        if count > 1 {
            report.errors.push(ValidationError::DuplicateConfig(cfg));
        }
    }

    report
}

// ---------------------------------------------------------------------------
// Eigenvalue validation
// ---------------------------------------------------------------------------

fn validate_eig(records: &[EigRecord], _skipped: &[SkippedLine], meta: &RunMetadata) -> ValidationReport {
    let mut config_nums: Vec<i64> = records.iter().map(|r| r.config_num).collect();
    config_nums.sort_unstable();
    config_nums.dedup();

    let total_configs = config_nums.len();
    let total_records = records.len();
    let mut report = ValidationReport::new(total_configs, total_records);

    check_csw_consistency(meta, &mut report);
    check_gaps(&config_nums, &mut report);

    for rec in records {
        if rec.min_eigval.is_none() {
            report.warnings.push(ValidationWarning::MissingEigenvalue {
                config: rec.config_num,
                which: "minimum",
            });
        }
        if rec.max_eigval.is_none() {
            report.warnings.push(ValidationWarning::MissingEigenvalue {
                config: rec.config_num,
                which: "maximum",
            });
        }
    }

    report
}

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

/// Detect gaps in a sorted list of config/trajectory numbers.
fn check_gaps(sorted_nums: &[i64], report: &mut ValidationReport) {
    for window in sorted_nums.windows(2) {
        let (a, b) = (window[0], window[1]);
        if b - a > 1 {
            let missing: Vec<i64> = (a + 1..b).collect();
            report.errors.push(ValidationError::MissingConfigs {
                gap_start: a,
                gap_end: b,
                missing,
            });
        }
    }
}

// ---------------------------------------------------------------------------
// Cross-file validation
// ---------------------------------------------------------------------------

/// Check that the config number sets across multiple parsed files align.
/// Returns a warning for each pair of files whose config sets differ.
pub fn validate_cross(outputs: &[(&str, &ParseOutput)]) -> Vec<ValidationWarning> {
    if outputs.len() < 2 { return vec![]; }
    let mut warnings = vec![];
    for i in 0..outputs.len() {
        for j in (i + 1)..outputs.len() {
            let (name_a, out_a) = outputs[i];
            let (name_b, out_b) = outputs[j];
            let set_a = config_nums_for(out_a);
            let set_b = config_nums_for(out_b);
            let only_in_a = set_a.difference(&set_b).count();
            let only_in_b = set_b.difference(&set_a).count();
            if only_in_a > 0 || only_in_b > 0 {
                warnings.push(ValidationWarning::CrossFileConfigMismatch {
                    type_a: name_a.to_string(),
                    type_b: name_b.to_string(),
                    only_in_a,
                    only_in_b,
                });
            }
        }
    }
    warnings
}

fn config_nums_for(output: &ParseOutput) -> std::collections::BTreeSet<i64> {
    match &output.records {
        Records::Semwall(recs)     => recs.iter().map(|r| r.config_num).collect(),
        Records::WilsonFlow(recs)  => recs.iter().map(|r| r.config_num).collect(),
        Records::Hmc(recs)         => recs.iter().map(|r| r.config_num).collect(),
        Records::Eigenvalues(recs) => recs.iter().map(|r| r.config_num).collect(),
    }
}

// ---------------------------------------------------------------------------
// Run consistency validation
// ---------------------------------------------------------------------------

/// Check that all parsed files come from the same physical run.
/// Returns an error for each run parameter that differs between any pair of files.
pub fn validate_run_consistency(outputs: &[(&str, &ParseOutput)]) -> Vec<ValidationError> {
    if outputs.len() < 2 { return vec![]; }
    let mut errors = vec![];
    for i in 0..outputs.len() {
        for j in (i + 1)..outputs.len() {
            let (name_a, out_a) = outputs[i];
            let (name_b, out_b) = outputs[j];
            let a = &out_a.metadata;
            let b = &out_b.metadata;

            check_str("gauge_group",
                a.gauge_group.as_deref(), b.gauge_group.as_deref(),
                name_a, name_b, &mut errors);
            check_str("fermion_representation",
                a.fermion_representation.as_deref(), b.fermion_representation.as_deref(),
                name_a, name_b, &mut errors);
            check_str("bc_gauge",
                a.bc_gauge.as_deref(), b.bc_gauge.as_deref(),
                name_a, name_b, &mut errors);
            check_str("bc_fermion",
                a.bc_fermion.as_deref(), b.bc_fermion.as_deref(),
                name_a, name_b, &mut errors);

            if let (Some(la), Some(lb)) = (a.lattice_size, b.lattice_size) {
                if la != lb {
                    errors.push(ValidationError::RunParameterMismatch {
                        field: "lattice_size",
                        type_a: name_a.to_string(),
                        value_a: format!("{}x{}x{}x{}", la[0], la[1], la[2], la[3]),
                        type_b: name_b.to_string(),
                        value_b: format!("{}x{}x{}x{}", lb[0], lb[1], lb[2], lb[3]),
                    });
                }
            }

            check_f64("beta", a.beta, b.beta, name_a, name_b, &mut errors);
            check_f64("mass", a.mass, b.mass, name_a, name_b, &mut errors);
            check_f64("csw", a.clover_csw(), b.clover_csw(), name_a, name_b, &mut errors);
            check_f64("mu", a.mu, b.mu, name_a, name_b, &mut errors);
        }
    }
    errors
}

fn check_str(
    field: &'static str,
    a: Option<&str>, b: Option<&str>,
    name_a: &str, name_b: &str,
    errors: &mut Vec<ValidationError>,
) {
    if let (Some(va), Some(vb)) = (a, b) {
        if va != vb {
            errors.push(ValidationError::RunParameterMismatch {
                field,
                type_a: name_a.to_string(), value_a: va.to_string(),
                type_b: name_b.to_string(), value_b: vb.to_string(),
            });
        }
    }
}

fn check_f64(
    field: &'static str,
    a: Option<f64>, b: Option<f64>,
    name_a: &str, name_b: &str,
    errors: &mut Vec<ValidationError>,
) {
    if let (Some(va), Some(vb)) = (a, b) {
        if (va - vb).abs() > 1e-9 {
            errors.push(ValidationError::RunParameterMismatch {
                field,
                type_a: name_a.to_string(), value_a: va.to_string(),
                type_b: name_b.to_string(), value_b: vb.to_string(),
            });
        }
    }
}
