mod aligner;
mod card;
mod cli;
mod db;
mod detection;
mod models;
mod output;
mod run;
mod update;

use anyhow::Result;
use clap::Parser;
use cli::{Cli, Commands};

fn main() -> Result<()> {
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();
    let cli = Cli::parse();
    match &cli.command {
        Commands::Update { db_dir, force } => update::run(db_dir, *force),
        Commands::Run {
            db_dir,
            input_type,
            input,
            output,
            threads,
            loose,
            keep_temp,
        } => run::run(db_dir, input_type, input, output, *threads, *loose, *keep_temp),
    }
}
