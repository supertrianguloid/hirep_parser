pub mod error;
pub mod metadata;
pub mod output;
pub mod parsers;
pub mod validation;

use std::path::Path;
use anyhow::Result;

pub use error::ParseError;
pub use metadata::RunMetadata;
pub use validation::ValidationReport;

/// A line that could not be parsed, collected for the ValidationReport.
#[derive(Debug, Clone)]
pub struct SkippedLine {
    pub line_number: usize,
    pub content: String,
    pub reason: String,
}

/// All records a parser can produce, keyed by measurement type.
/// New variants are added here as new file types are supported.
pub enum Records {
    Semwall(Vec<parsers::semwall::SemwallRecord>),
    WilsonFlow(Vec<parsers::wilson_flow::WfRecord>),
    Hmc(Vec<parsers::hmc::HmcRecord>),
    Eigenvalues(Vec<parsers::eigenvalues::EigRecord>),
}

/// Output from a single file parse.
pub struct ParseOutput {
    pub metadata: RunMetadata,
    pub records: Records,
    /// Secondary measurement records extracted from the same file (e.g. semwall embedded in HMC).
    pub secondary_records: Option<Records>,
    pub skipped_lines: Vec<SkippedLine>,
}

/// Implemented by every supported HiRep file format.
pub trait MeasurementParser: Send + Sync {
    fn name(&self) -> &'static str;
    fn parse_file(&self, path: &Path) -> Result<ParseOutput>;
}
