use serde::Serialize;

/// Metadata extracted from the file header.
#[derive(Debug, Default, Clone, Serialize)]
pub struct RunMetadata {
    pub gauge_group: Option<String>,
    pub lattice_size: Option<[u32; 4]>,
    pub fermion_representation: Option<String>,
    pub beta: Option<f64>,
    pub mass: Option<f64>,
    pub bc_gauge: Option<String>,
    pub bc_fermion: Option<String>,
    /// All distinct cSW "reset to" values seen; validated to be a single value.
    pub csw_reset_values: Vec<f64>,
    pub wf_tmax: Option<f64>,
    pub wf_dt: Option<f64>,
    pub wf_n_measures: Option<u32>,
    pub wf_integrator: Option<String>,
    pub mu: Option<f64>,
    /// Per-config plaquettes — not written to output; used for validation only.
    #[serde(skip)]
    pub plaquettes: Vec<(i64, f64)>,
}

impl RunMetadata {
    /// The effective cSW value (first "reset to" value seen in the file).
    pub fn clover_csw(&self) -> Option<f64> {
        self.csw_reset_values.first().copied()
    }
}
