//! rrgi: output-invariant Rust port of the core of the Resistance Gene Identifier 6.0.8.

pub mod blastxml;
pub mod bwt;
pub mod codon_table;
pub mod database;
pub mod dbmanage;
pub mod kmer_query;
pub mod fasthash;
pub mod metamodel;
pub mod models;
pub mod py;
pub mod pycsv;
pub mod pyjson;
pub mod rgi_main;
pub mod seqio;
#[macro_use]
pub mod settings;
pub mod simple;
pub mod tsv;

use clap::{Args, Parser, Subcommand};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "rrgi",
    version = settings::SOFTWARE_VERSION,
    about = format!("{} - {}", settings::APP_NAME, settings::SOFTWARE_VERSION),
    long_about = settings::SOFTWARE_SUMMARY,
    after_help = "Examples:
  rrgi db --auto                       download and load the latest CARD and Resistomes & Variants data
  rrgi db --card broadstreet-v4.0.2.tar.bz2 --variants prevalence-v4.0.2.tar.bz2
  rrgi db                              show what is loaded
  rrgi run -i genome.fasta -o out/genome
  rrgi run -i proteins.faa -o out/proteins --include_loose
  rrgi run -i R1.fastq.gz -2 R2.fastq.gz -o out/sample --include_wildcard --kmers

RGI-compatible commands, with RGI's options and outputs, are also available: main, bwt, \
kmer_query, tab, load, auto_load, clean, database, card_annotation, wildcard_annotation \
(e.g. `rrgi main --help`)."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

fn lower_choice(choices: &'static [&'static str]) -> impl Fn(&str) -> Result<String, String> + Clone {
    move |s: &str| {
        let l = s.to_lowercase();
        if choices.contains(&l.as_str()) {
            Ok(l)
        } else {
            Err(format!("invalid choice: '{}' (choose from {})", l, choices.join(", ")))
        }
    }
}

fn upper_choice(choices: &'static [&'static str]) -> impl Fn(&str) -> Result<String, String> + Clone {
    move |s: &str| {
        let u = s.to_uppercase();
        if choices.contains(&u.as_str()) {
            Ok(u)
        } else {
            Err(format!("invalid choice: '{}' (choose from {})", u, choices.join(", ")))
        }
    }
}

#[derive(Subcommand)]
enum Command {
    /// Annotate contigs, genes, proteins or reads; the input type is detected from the file
    Run(simple::RunArgs),
    /// Show, load (from local files or downloaded with --auto) or remove the CARD databases
    Db(simple::DbArgs),
    /// Runs rgi application
    #[command(hide = true)]
    Main(MainCmd),
    /// Creates a Tab-delimited from rgi results
    #[command(hide = true)]
    Tab {
        /// must be a rgi json result file
        #[arg(short = 'i', long = "afile")]
        afile: PathBuf,
    },
    /// Loads CARD database, annotations and k-mer database
    #[command(hide = true)]
    Load(LoadCmd),
    /// Automatically loads CARD database, annotations and k-mer database
    #[command(name = "auto_load", hide = true)]
    AutoLoad {
        #[arg(long = "local")]
        local_database: bool,
        #[arg(long)]
        clean: bool,
        #[arg(long)]
        debug: bool,
        /// load only CARD canonical data
        #[arg(long)]
        canonical: bool,
    },
    /// Removes BLAST databases and temporary files
    #[command(hide = true)]
    Clean {
        #[arg(long = "local")]
        local_database: bool,
        #[arg(long)]
        debug: bool,
    },
    /// Information on installed card database
    #[command(hide = true)]
    Database {
        /// prints data version number
        #[arg(short = 'v', long = "version", required = true)]
        version: bool,
        #[arg(long = "local")]
        local_database: bool,
        /// data version number used for `rgi bwt` and `rgi main` (default: rgi main)
        #[arg(long)]
        all: bool,
    },
    /// Align short reads to CARD (KMA only)
    #[command(hide = true)]
    Bwt(bwt::BwtArgs),
    /// Create fasta files with annotations from card.json
    #[command(name = "card_annotation", hide = true)]
    CardAnnotation {
        #[arg(short = 'i', long = "input")]
        input: PathBuf,
        #[arg(long)]
        ncbi: bool,
        #[arg(long)]
        debug: bool,
    },
    /// Create fasta files with annotations from variants
    #[command(name = "wildcard_annotation", hide = true)]
    WildcardAnnotation {
        #[arg(short = 'i', long = "input_directory")]
        input_directory: PathBuf,
        #[arg(short = 'v', long = "version")]
        version: String,
        #[arg(short = 'j', long = "card_json")]
        card_json: PathBuf,
        #[arg(long)]
        debug: bool,
    },
    /// Tests sequences using CARD*k-mers
    #[command(name = "kmer_query", hide = true)]
    KmerQuery(kmer_query::KmerQueryArgs),
}

#[derive(Args)]
struct MainCmd {
    /// input file must be in either FASTA (contig and protein) or gzip format! e.g myFile.fasta, myFasta.fasta.gz
    #[arg(short = 'i', long = "input_sequence")]
    input_sequence: PathBuf,
    /// output folder and base filename
    #[arg(short = 'o', long = "output_file")]
    output_file: PathBuf,
    /// specify data input type (default = contig)
    #[arg(short = 't', long = "input_type", default_value = "contig", value_parser = lower_choice(&["contig", "protein"]))]
    input_type: String,
    /// specify alignment tool (DIAMOND; BLAST is no longer supported)
    #[arg(short = 'a', long = "alignment_tool", default_value = "DIAMOND", value_parser = upper_choice(&["DIAMOND"]))]
    aligner: String,
    /// number of threads (CPUs) to use in the homology search
    #[arg(short = 'n', long = "threads", default_value_t = settings::cpu_count())]
    threads: usize,
    /// include loose hits in addition to strict and perfect hits
    #[arg(long = "include_loose")]
    loose: bool,
    /// include hits nudged from loose to strict hits
    #[arg(long = "include_nudge")]
    include_nudge: bool,
    /// use local database (default: uses database in executable directory)
    #[arg(long = "local")]
    local_database: bool,
    /// removes temporary files
    #[arg(long)]
    clean: bool,
    /// keeps Prodigal CDS when used with --clean
    #[arg(long)]
    keep: bool,
    /// debug mode
    #[arg(long)]
    debug: bool,
    /// use for short contigs to predict partial genes
    #[arg(long = "low_quality")]
    low_quality: bool,
    /// specify a data-type (default = NA)
    #[arg(short = 'd', long = "data", default_value = "NA", value_parser = ["wgs", "plasmid", "chromosome", "NA"])]
    data: String,
    /// specify ORF finding tool (default = PRODIGAL)
    #[arg(short = 'g', long = "orf_finder", default_value = "PRODIGAL", value_parser = upper_choice(&["PRODIGAL", "PYRODIGAL"]))]
    orf_finder: String,
    /// annotate CARD gene cluster and efflux pump system meta-models (rrgi extension)
    #[arg(long = "include_meta_models")]
    include_meta_models: bool,
}

#[derive(Args)]
struct LoadCmd {
    /// must be a card database json file
    #[arg(short = 'i', long = "card_json")]
    card_json: PathBuf,
    #[arg(long = "card_annotation")]
    card_annotation: Option<PathBuf>,
    #[arg(long = "card_annotation_all_models")]
    card_annotation_all_models: Option<PathBuf>,
    #[arg(long = "wildcard_annotation")]
    wildcard_annotation: Option<PathBuf>,
    #[arg(long = "wildcard_annotation_all_models")]
    wildcard_annotation_all_models: Option<PathBuf>,
    #[arg(long = "wildcard_index")]
    wildcard_index: Option<PathBuf>,
    #[arg(long = "wildcard_version")]
    wildcard_version: Option<String>,
    #[arg(long = "baits_annotation")]
    baits_annotation: Option<PathBuf>,
    #[arg(long = "baits_index")]
    baits_index: Option<PathBuf>,
    #[arg(long = "kmer_database")]
    kmer_database: Option<PathBuf>,
    #[arg(long = "amr_kmers")]
    amr_kmers: Option<PathBuf>,
    #[arg(long = "kmer_size")]
    kmer_size: Option<String>,
    #[arg(long = "local")]
    local_database: bool,
    #[arg(long)]
    debug: bool,
}

fn run() -> anyhow::Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Command::Run(a) => simple::run(a),
        Command::Db(a) => simple::db(a),
        Command::Main(m) => {
            settings::set_debug(m.debug);
            let _ = &m.data;
            rgi_main::run(rgi_main::MainArgs {
                input_sequence: m.input_sequence,
                output_file: m.output_file,
                input_type: m.input_type,
                aligner: m.aligner,
                threads: m.threads,
                loose: m.loose,
                include_nudge: m.include_nudge,
                local_database: m.local_database,
                clean: m.clean,
                keep: m.keep,
                low_quality: m.low_quality,
                orf_finder: m.orf_finder,
                include_meta_models: m.include_meta_models,
            })
        }
        Command::Tab { afile } => tsv::run(&afile),
        Command::Load(l) => {
            settings::set_debug(l.debug);
            dbmanage::load(&dbmanage::LoadArgs {
                card_json: l.card_json,
                card_annotation: l.card_annotation,
                card_annotation_all_models: l.card_annotation_all_models,
                wildcard_annotation: l.wildcard_annotation,
                wildcard_annotation_all_models: l.wildcard_annotation_all_models,
                wildcard_index: l.wildcard_index,
                wildcard_version: l.wildcard_version,
                baits_annotation: l.baits_annotation,
                baits_index: l.baits_index,
                kmer_database: l.kmer_database,
                amr_kmers: l.amr_kmers,
                kmer_size: l.kmer_size,
                local_database: l.local_database,
            })
        }
        Command::AutoLoad { local_database, clean, debug, canonical } => {
            settings::set_debug(debug);
            dbmanage::auto_load(local_database, clean, debug, canonical)
        }
        Command::Clean { local_database, debug } => {
            settings::set_debug(debug);
            dbmanage::clean(local_database)
        }
        Command::Database { version: _, local_database, all } => {
            print!("{}", dbmanage::database(local_database, all)?);
            Ok(())
        }
        Command::Bwt(a) => {
            settings::set_debug(a.debug);
            bwt::run(a)
        }
        Command::CardAnnotation { input, ncbi, debug } => {
            settings::set_debug(debug);
            dbmanage::card_annotation(&input, ncbi)
        }
        Command::WildcardAnnotation { input_directory, version, card_json, debug } => {
            settings::set_debug(debug);
            let _ = card_json;
            dbmanage::wildcard_annotation(&input_directory, &version)
        }
        Command::KmerQuery(a) => {
            settings::set_debug(a.debug);
            kmer_query::run(a)
        }
    }
}

fn main() {
    if let Err(e) = run() {
        crate::error!("{:#}", e);
        eprintln!("rrgi: error: {e:#}");
        std::process::exit(1);
    }
}
