use thiserror::Error;

#[derive(Error, Debug)]
pub enum ParseError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("line {line}: expected {expected} fields, got {actual}")]
    WrongFieldCount { line: usize, expected: usize, actual: usize },

    #[error("line {line}: cannot parse float '{value}'")]
    FloatParse { line: usize, value: String },

    #[error("line {line}: cannot parse integer '{value}'")]
    IntParse { line: usize, value: String },

    #[error("line {line}: missing required field '{field}'")]
    MissingField { line: usize, field: &'static str },

    #[error("line {line}: no active configuration context")]
    NoActiveConfig { line: usize },
}
