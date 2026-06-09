use std::path::PathBuf;
use clap::{Parser, Subcommand};
use anyhow::Result;

use hirep_parse::{MeasurementParser, ParseOutput};
use hirep_parse::parsers::detect_parser;
use hirep_parse::validation::{validate, validate_secondary, validate_cross, validate_run_consistency};
use hirep_parse::output::write_json_dir;

#[derive(Parser)]
#[command(name = "hirep_parse", about = "Parse and validate HiRep lattice simulation output files")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Parse one or more HiRep output files and write Parquet to an output directory
    Parse {
        /// Input file(s) — auto-detected by type
        #[arg(required = true, num_args = 1..)]
        input: Vec<PathBuf>,

        /// Output directory (created if absent)
        #[arg(short, long, default_value = "hirep_out")]
        output: PathBuf,

        /// Force a specific parser [semwall, wf, hmc]
        #[arg(long)]
        parser: Option<String>,

        /// Exit with non-zero status on any validation error
        #[arg(long)]
        strict: bool,
    },

    /// Validate file(s) and print a summary without writing output
    Validate {
        /// Input file(s)
        #[arg(required = true, num_args = 1..)]
        input: Vec<PathBuf>,

        /// Force a specific parser [semwall, wf, hmc]
        #[arg(long)]
        parser: Option<String>,
    },

    /// Print metadata from the file header
    Info {
        input: PathBuf,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Command::Parse { input, output, parser: _parser_override, strict } => {
            let mut pairs: Vec<(Box<dyn MeasurementParser>, ParseOutput)> = Vec::new();

            for path in &input {
                eprintln!("Parsing: {}", path.display());
                let parser = detect_parser(path)?;
                eprintln!("  Detected: {}", parser.name());

                let mut out = parser.parse_file(path)?;
                let report = validate(&mut out);

                eprintln!(
                    "  {} configs, {} records, {} errors, {} warnings",
                    report.total_configs,
                    report.total_records,
                    report.errors.len(),
                    report.warnings.len(),
                );

                for e in &report.errors {
                    eprintln!("  ERROR: {e}");
                }
                for w in &report.warnings {
                    eprintln!("  WARN:  {w}");
                }

                if let Some(sec) = validate_secondary(&out) {
                    eprintln!(
                        "  [online semwall] {} configs, {} records, {} errors, {} warnings",
                        sec.total_configs, sec.total_records,
                        sec.errors.len(), sec.warnings.len(),
                    );
                    for e in &sec.errors {
                        eprintln!("  SEMWALL ERROR: {e}");
                    }
                    for w in &sec.warnings {
                        eprintln!("  SEMWALL WARN:  {w}");
                    }
                }

                if strict && !report.is_valid() {
                    anyhow::bail!("Validation failed for '{}' (--strict mode)", path.display());
                }

                pairs.push((parser, out));
            }

            let named: Vec<(&str, &ParseOutput)> = pairs.iter().map(|(p, o)| (p.name(), o)).collect();

            let consistency_errors = validate_run_consistency(&named);
            for e in &consistency_errors {
                eprintln!("  ERROR: {e}");
            }
            if !consistency_errors.is_empty() {
                anyhow::bail!("Files are from different runs — refusing to combine them");
            }

            for w in validate_cross(&named) {
                eprintln!("  CROSS-FILE WARN: {w}");
            }

            write_json_dir(&pairs, &output)?;
            eprintln!("Done → {}", output.display());
        }

        Command::Validate { input, parser: _parser_override } => {
            let mut any_error = false;
            let mut pairs: Vec<(Box<dyn MeasurementParser>, ParseOutput)> = Vec::new();

            for path in &input {
                eprintln!("Validating: {}", path.display());
                let parser = detect_parser(path)?;
                eprintln!("  Detected: {}", parser.name());

                let mut out = parser.parse_file(path)?;
                let report = validate(&mut out);

                println!("File: {}", path.display());
                println!(
                    "  Configs: {}, Records: {}",
                    report.total_configs, report.total_records
                );
                for e in &report.errors {
                    println!("  ERROR: {e}");
                    any_error = true;
                }
                for w in &report.warnings {
                    println!("  WARN:  {w}");
                }
                if report.is_valid() {
                    println!("  OK — no errors");
                }

                pairs.push((parser, out));
            }

            let named: Vec<(&str, &ParseOutput)> = pairs.iter().map(|(p, o)| (p.name(), o)).collect();

            for e in validate_run_consistency(&named) {
                println!("  CROSS-FILE ERROR: {e}");
                any_error = true;
            }
            for w in validate_cross(&named) {
                println!("  CROSS-FILE WARN: {w}");
            }

            if any_error {
                std::process::exit(1);
            }
        }

        Command::Info { input } => {
            let parser = detect_parser(&input)?;
            let out = parser.parse_file(&input)?;
            let meta = &out.metadata;

            println!("File:        {}", input.display());
            println!("Parser:      {}", parser.name());
            if let Some(g) = &meta.gauge_group {
                println!("Gauge group: {g}");
            }
            if let Some([t, x, y, z]) = meta.lattice_size {
                println!("Lattice:     {t}x{x}x{y}x{z}");
            }
            println!("Plaquettes:  {} logged", meta.plaquettes.len());
        }
    }

    Ok(())
}
