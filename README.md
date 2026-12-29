# rrgi

A slightly painfully created rust port of the core of the [Resistance Gene Identifier](https://github.com/arpcard/rgi)
(RGI).

## Install

With [pixi](https://pixi.sh) (Linux x86-64). It installs Rust and every tool rrgi calls (DIAMOND, BLAST+,
Prodigal, KMA, samtools, bamtools, bedtools), so nothing else is needed:

```sh
git clone https://github.com/maguire-lab/rrgi
cd rrgi
pixi run install           # build rrgi and install it into the project's pixi environment
pixi run rrgi db --auto    # download and load the latest CARD + Resistomes & Variants data
pixi shell                 # put rrgi and its tools on PATH
```

`db --auto` is a download of about 2 GB. If you only annotate genomes or proteins, `card.json` is enough:

```sh
mkdir card && wget -O card/card.tar.bz2 https://card.mcmaster.ca/latest/data
tar -xjf card/card.tar.bz2 -C card
pixi run rrgi db --card card
```

The databases are kept inside the pixi environment, so load them again if you delete `.pixi`, or set
`DB_PATH` and `DATA_PATH` to keep them elsewhere (see [Building](#building)). After `git pull`, run
`pixi run install` again. To install without pixi, see [Building](#building).

## Quick start

```sh
rrgi db --auto                         # download and load the latest CARD + Resistomes & Variants data
mkdir -p out                           # the output directory must exist
rrgi run -i genome.fasta -o out/genome # contigs: Prodigal + DIAMOND, like rgi main
rrgi run -i R1.fastq.gz -2 R2.fastq.gz -o out/sample --include_wildcard --kmers
```

Two commands cover everyday use. Both only choose which RGI command to run and with what
arguments, so their output files are exactly those of the RGI commands they stand for.

### `rrgi run`

Annotates one input. The type is read from the file content, compressed or not (`-t` overrides it):

| input | detected as | runs |
|---|---|---|
| FASTQ (`@`), with or without `-2` | reads | `rgi bwt -a kma` (paired, or interleaved/single file) |
| FASTA (`>`), at least 90% of residues A/C/G/T/U/N | contig | `rgi main -t contig` |
| other FASTA | protein | `rgi main -t protein` |

`--include_meta_models` additionally annotates CARD's meta-models (see below). `--kmers` then
predicts each hit's pathogen of origin with `rgi kmer_query` (`--rgi` on
`{output}.json`, or `--bwt` on `{output}.sorted.length_100.bam`). It uses the largest loaded
k-mer size unless `--kmer_size` is given, and a minimum of 10 k-mers unless `--kmer_min` is.
`--include_wildcard` adds the Resistomes & Variants context (pathogens, genomes, plasmids) to
read reports. Options that do not apply to the detected type (`--include_loose` on reads,
`--include_wildcard` on contigs, `-2` with FASTA) are errors rather than being ignored. A
missing k-mer database is reported before the annotation starts.

### `rrgi db`

| command | does |
|---|---|
| `rrgi db` | show the loaded database versions |
| `rrgi db --auto [--canonical]` | download the latest data from card.mcmaster.ca, then load it |
| `rrgi db --card X [--variants Y]` | load local downloads |
| `rrgi db --clean` | remove the loaded databases (as `rgi clean`) |

`--card` takes `card.json`, its directory, or the CARD archive (`broadstreet-v*.tar.bz2`).
`--variants` takes the Resistomes & Variants directory or archive (`prevalence-v*.tar.bz2`), with
or without its `.gz` files decompressed. Its version comes from the archive or directory name,
or from `--variants_version`. Loading follows `rgi auto_load`: `card_annotation`,
`wildcard_annotation`, `clean`, then one `load` with every annotation, the R&V index and the
61-mer files. `--kmer_size 15,61` picks other sizes. When there is no 61-mer data, every size
present is loaded. Intermediate files go to a temporary directory in the current directory,
or to `--work_dir` if you want to keep them.

## Meta-models

CARD curates two meta-model types that describe a complex rather than a single gene, and that
RGI 6.0.8 does not implement yet: **gene cluster** (ARO 40298, e.g. the glycopeptide
resistance clusters) and **efflux pump system** (ARO 41112, e.g. AcrAB-TolC). Each lists the
component detection models of the complex. `--include_meta_models` on `rrgi run` or `rrgi main`
reports, for every such meta-model, which components were detected and whether the complex is
therefore complete. It adds:

* **a flag**, `--include_meta_models`, off by default;
* **a column**, `Meta_Models`, appended to `{output}.txt` — for each reported gene, the complete
  meta-models it is a component of;
* **an identifier** for a complex whose components were all detected, as
  `name (ARO:accession)`, e.g. `AcrAB-TolC (ARO:3000384)`.

It also writes `{output}.metamodel.txt` (a row per meta-model: completeness, components detected
versus required, gene order, contigs, and the component names found and missing) and
`{output}.metamodel.json`, the sidecar `rrgi tab` reads to rebuild the column.

Two judgement calls, both visible in the report:

* **Completeness counts only components card.json can resolve to a detection model.** Several
  curated meta-models list components that have no model at all — AcrAB-TolC lists model 2776,
  VanB lists ARO 39350 — and requiring them would make those complexes unreportable. The number
  skipped appears as `Components_Unresolvable`. A complex whose components are all unresolvable
  is never called complete.
* **Gene order is reported, never required.** For gene clusters the curated order (the 40297
  parameter, with its `C`/`R`/`A` core, regulatory and accessory roles) is compared with where
  the components landed, and `Gene_Order` says `Correct`, `Incorrect`, or `n/a` when it could not
  be checked — protein input has no coordinates, and components on different contigs are not
  comparable. Detection itself depends on presence alone, so fragmented assemblies still report.
  A reversed run of genes counts as correct, since that is the same operon on the other strand.

Components detected only as **Loose** hits do not count; a component needs Perfect or Strict.

Given an input holding every component protein in CARD, 35 of the 36 meta-models come out
complete. The exception is `MexEF-OprN with MvaT deletion`, and it is instructive: MvaT is a
protein **knockout** model, so it resolves to a real model but can never be detected, because
knockout models are not implemented. Note also that its phenotype requires MvaT to be *absent*,
so for a meta-model with a knockout component, "all components present" is not the right test in
the first place. Supporting those properly means implementing knockout models.

## Alignment

`rgi main` offers BLAST (its default) or DIAMOND for the protein homology search. rrgi supports
**DIAMOND only**: `-a BLAST` is rejected, and `-a` defaults to `DIAMOND`. On a 6.6 Mb draft
genome DIAMOND takes 0.92s where `blastp` takes about 25s. That is most of why Python RGI takes
74.8s on that genome with its default aligner and 29.4s with `-a DIAMOND`, and why rrgi, which
took 38s in 1.4 GB when it still had a BLAST path, now takes 8.6s in 261 MB (see *Performance*
below).

**This changes which genes are called, so it changes results.** rrgi runs DIAMOND with exactly RGI's
options, so treat its output as equivalent to `rgi main -a DIAMOND` and never to RGI's default. Perfect
and Strict hits over 64 genomes of clinically important bacteria, compared with RGI 6.0.8:

| RGI mode | RGI hits | rrgi hits | result |
|---|---|---|---|
| `-a DIAMOND` | 943 | 950 | the same, plus 7 hits that a bug makes RGI 6.0.8 drop |
| default (BLAST) | 1145 | 950 | 898 the same, 25 a different gene at the same ORF, 222 BLAST only, 27 rrgi only |

CARD's cut-offs are BLAST bitscores, and DIAMOND scores the same alignments lower, so hits near a cut-off
are reported as Loose. The losses include `gyrA` and `parC` fluoroquinolone models and, in one genome, a
100% identical `QnrB4`. A lost component also makes the corresponding meta-model read as incomplete.

BLAST has not gone away entirely. `blastn`, with a nucleotide `makeblastdb` of the query
contigs, still calls the rRNA gene variant models, because DIAMOND has no nucleotide-to-
nucleotide search and, more to the point, CARD's rRNA models decide Strict against a BLAST
`pass_bitscore`, which DIAMOND reproduces and minimap2 and friends do not. Those two calls cost
0.27s of an 8.6s run, so there is nothing to gain by replacing them. `rgi load` no longer builds
the protein BLAST database (`protein.db.*`), only the DIAMOND one; `.ncbirc` is still written,
since `blastn` reads it.

## Scope

The RGI commands themselves stay available under their RGI names and options. They are left
out of `rrgi --help` but documented by `rrgi <command> --help`.

| RGI command | rrgi | Notes |
|---|---|---|
| `rgi main` | `rrgi main` | contig (Prodigal) and protein input; DIAMOND only; `--include_loose`, `--include_nudge`, `--low_quality`, `--clean`, `--keep`, gzip/bzip2 input |
| `rgi tab` | `rrgi tab` | |
| `rgi bwt` | `rrgi bwt` | KMA only; `--include_wildcard` adds the Resistomes & Variants context (observed pathogens, genomes, plasmids, reference allele source); `--include_other_models` |
| `rgi kmer_query` | `rrgi kmer_query` | `--rgi`, `--bwt`, `--fasta` (pathogen-of-origin prediction) |
| `rgi load` | `rrgi load` | card.json, CARD/WildCARD annotations, R&V index, k-mer database, AMR k-mers, baits files |
| `rgi auto_load` | `rrgi auto_load` | downloads with `wget`, then runs the commands below |
| `rgi clean` | `rrgi clean` | |
| `rgi database` | `rrgi database` | `-v`, `--all`, `--local` |
| `rgi card_annotation` | `rrgi card_annotation` | `--ncbi` |
| `rgi wildcard_annotation` | `rrgi wildcard_annotation` | |

Not ported: `heatmap`, `parser`, `galaxy`, `tm`, `kmer_build`, `remove_duplicates`, `main -a
BLAST` (see [Alignment](#alignment)), the bowtie2 and bwa aligners of `bwt`,
`bwt --include_baits`, and `main -g PYRODIGAL`.

The command-line flags are RGI's, spelled the same way (for example `--include_wildcard`,
`--output_file`).

## Building

`pixi run install` and `pixi run test` do this inside the pixi environment (see [Install](#install)).
Without pixi you need a Rust toolchain and a C compiler:

```sh
cargo build --release      # binary: target/release/rrgi
cargo test --release
```

At run time rrgi needs `prodigal`, `diamond`, BLAST+ (`blastn` and `makeblastdb`, for the rRNA
models only), `kma`, `samtools`, `bamtools` and `bedtools` on `PATH`,
plus `wget` and `tar` for `db --auto`, `auto_load` and archives.

Databases live in `<executable dir>/_db` and `<executable dir>/_data` (or `./localDB` with
`--local`), as in RGI. The environment variables `DB_PATH` and `DATA_PATH` override both
locations. The parity scripts use them to keep the Python and Rust databases apart.

### Deliberate differences

* **Exit status.** Where RGI logs an error and calls `exit()` (status 0), or dies with a
  traceback, rrgi prints `rrgi: error: …` and exits with status 1.
* **Deterministic ordering.** `bwt` collects per-reference summaries with
  `ThreadPoolExecutor` + `as_completed`, so RGI's report row order depends on thread
  scheduling. rrgi reports references in BAM order. Likewise `kmer_query -n N` merges worker
  results in input order (RGI uses completion order). For a fixed input, rrgi output does not
  depend on `-n`, except where an external tool itself is thread-sensitive (KMA's SAM record
  order).
* **Memory.** `bwt` streams the R&V index and keeps only the models that were hit.
  `kmer_query` streams the k-mer database and keeps only the k-mers present in the query
  sequences. `wildcard_annotation` streams the index. RGI loads all of these into memory.
* `kmer_query` requires `-k >= 1`. 
* **Prodigal is run over chunks of the contigs.** With `-p meta` (`--low_quality`, or any
  input whose shortest contig is under 20 kb) Prodigal calls genes one sequence at a time, so
  with `-n > 1` and more than one contig rrgi splits the input into byte ranges cut at `>`
  lines, runs one Prodigal per chunk, and reassembles the four output files, restoring the
  sequence ordinal each chunk restarted at 1 (`seqnum=` and `ID=n_m`). The four files are
  byte-identical to the single run; `-p single`, which trains on the whole input, is never
  split. Use `-n 1` for one Prodigal process.

