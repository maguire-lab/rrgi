use clap::{Parser, Subcommand};
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "rrgi", about = "Resistance Gene Identifier (Rust)", version)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

#[derive(Subcommand)]
pub enum Commands {
    /// Download and index the latest CARD database
    Update {
        /// Directory to store CARD database files
        #[arg(short, long, default_value = "card-db", env = "RRGI_DB_DIR")]
        db_dir: PathBuf,

        /// Force re-download even if current version matches
        #[arg(short, long)]
        force: bool,
    },

    /// Identify resistance genes in input sequences
    Run {
        /// Directory containing CARD database (produced by `update`)
        #[arg(short, long, default_value = "card-db", env = "RRGI_DB_DIR")]
        db_dir: PathBuf,

        /// Input type
        #[arg(long, value_enum)]
        input_type: InputType,

        /// Input file(s)
        #[arg(short = 'i', long, required = true)]
        input: Vec<PathBuf>,

        /// Output prefix
        #[arg(short, long, default_value = "rrgi_output")]
        output: PathBuf,

        /// Number of threads
        #[arg(short, long, default_value_t = 4, env = "RRGI_THREADS")]
        threads: usize,

        /// Include Loose hits in output
        #[arg(long)]
        loose: bool,

        /// Keep temporary files
        #[arg(long)]
        keep_temp: bool,
    },
}

#[derive(clap::ValueEnum, Clone, Debug)]
pub enum InputType {
    /// Assembled contigs (prodigal will call ORFs)
    Contig,
    /// Pre-called protein ORFs
    Orf,
    /// Short reads (KMA will be used)
    Read,
}
