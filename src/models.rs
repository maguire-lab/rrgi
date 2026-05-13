use serde::{Deserialize, Serialize};

pub const MODEL_HOMOLOG: &str = "protein homolog model";
pub const MODEL_VARIANT: &str = "protein variant model";
pub const MODEL_RRNA: &str = "rRNA gene variant model";
pub const MODEL_OVEREXPRESSION: &str = "protein overexpression model";

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CardModel {
    pub model_id: String,
    pub model_name: String,
    pub model_type: String,
    pub model_type_id: String,
    pub aro_accession: String,
    pub aro_name: String,
    pub card_short_name: String,
    pub blastp_bit_score: Option<f64>,
    pub blastn_bit_score: Option<f64>,
    pub snps: Vec<String>,
    pub sequences: Vec<CardSequence>,
    pub drug_classes: Vec<String>,
    pub gene_families: Vec<String>,
    pub resistance_mechanisms: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CardSequence {
    pub seq_id: String,
    pub model_id: String,
    pub protein_accession: String,
    pub protein_sequence: String,
    pub dna_accession: String,
    pub dna_sequence: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlastHit {
    pub query_id: String,
    pub subject_id: String,
    pub pct_identity: f64,
    pub alignment_length: u64,
    pub query_start: u64,
    pub query_end: u64,
    pub subject_start: u64,
    pub subject_end: u64,
    pub evalue: f64,
    pub bit_score: f64,
    pub query_seq: String,
    pub subject_seq: String,
    pub query_length: u64,
    pub subject_length: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KmaHit {
    pub template_id: String,
    pub query_id: String,
    pub score: f64,
    pub pct_identity: f64,
    pub depth: f64,
    pub query_coverage: f64,
    pub template_coverage: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum MatchType {
    Perfect,
    Strict,
    Loose,
}

impl std::fmt::Display for MatchType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            MatchType::Perfect => write!(f, "Perfect"),
            MatchType::Strict => write!(f, "Strict"),
            MatchType::Loose => write!(f, "Loose"),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RgiHit {
    pub query_id: String,
    pub model_id: String,
    pub model_name: String,
    pub model_type: String,
    pub aro_accession: String,
    pub card_short_name: String,
    pub match_type: MatchType,
    pub pct_identity: f64,
    pub bit_score: f64,
    pub evalue: f64,
    pub snps_in_best_hit: Vec<String>,
    pub drug_classes: Vec<String>,
    pub gene_families: Vec<String>,
    pub resistance_mechanisms: Vec<String>,
}

/// Parse tabular BLAST output (outfmt 6 + qlen slen qseq sseq)
pub fn parse_blast_tabular(output: &str) -> Vec<BlastHit> {
    let mut hits = Vec::new();
    for line in output.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 14 {
            continue;
        }
        let Ok(pct_identity) = cols[2].parse::<f64>() else { continue };
        let Ok(alignment_length) = cols[3].parse::<u64>() else { continue };
        let Ok(query_start) = cols[6].parse::<u64>() else { continue };
        let Ok(query_end) = cols[7].parse::<u64>() else { continue };
        let Ok(subject_start) = cols[8].parse::<u64>() else { continue };
        let Ok(subject_end) = cols[9].parse::<u64>() else { continue };
        let Ok(evalue) = cols[10].parse::<f64>() else { continue };
        let Ok(bit_score) = cols[11].parse::<f64>() else { continue };
        let Ok(query_length) = cols[12].parse::<u64>() else { continue };
        let Ok(subject_length) = cols[13].parse::<u64>() else { continue };
        hits.push(BlastHit {
            query_id: cols[0].to_string(),
            subject_id: cols[1].to_string(),
            pct_identity,
            alignment_length,
            query_start,
            query_end,
            subject_start,
            subject_end,
            evalue,
            bit_score,
            query_seq: cols.get(14).unwrap_or(&"").to_string(),
            subject_seq: cols.get(15).unwrap_or(&"").to_string(),
            query_length,
            subject_length,
        });
    }
    hits
}

/// Subject ID format in BLAST DBs: {model_id}|{seq_id}
pub fn parse_subject_id(subject_id: &str) -> Option<(&str, &str)> {
    subject_id.split_once('|')
}

/// Find SNP mutations in a query alignment vs. reference.
/// snp_list: e.g. ["A23T", "G100V"]
/// query_seq / subject_seq: gapped alignment strings from BLAST
/// subject_start: 1-based start on reference
pub fn find_snps_in_alignment(
    snp_list: &[String],
    query_seq: &str,
    subject_seq: &str,
    subject_start: u64,
) -> Vec<String> {
    let mut found = Vec::new();
    let q_chars: Vec<char> = query_seq.chars().collect();
    let s_chars: Vec<char> = subject_seq.chars().collect();
    // map reference positions (ungapped) → alignment columns
    let mut ref_pos = subject_start as usize; // 1-based
    let mut col_map: Vec<(usize, char, char)> = Vec::new(); // (ref_1based, ref_aa, query_aa)
    for i in 0..s_chars.len() {
        if s_chars[i] != '-' {
            col_map.push((ref_pos, s_chars[i], q_chars[i]));
            ref_pos += 1;
        }
    }
    for snp in snp_list {
        if let Some(hit) = check_snp(snp, &col_map) {
            found.push(hit);
        }
    }
    found
}

fn check_snp(snp: &str, col_map: &[(usize, char, char)]) -> Option<String> {
    // Format: [wt_aa][pos][mut_aa]  e.g. A23T, R184Q, a1499g (nucleotide lowercase)
    let snp_upper = snp.to_uppercase();
    let bytes = snp_upper.as_bytes();
    if bytes.len() < 3 {
        return None;
    }
    // find boundary between leading letters and digits
    let start_digit = bytes.iter().position(|&b| b.is_ascii_digit())?;
    let end_digit = bytes[start_digit..]
        .iter()
        .position(|&b| !b.is_ascii_digit())
        .map(|p| p + start_digit)
        .unwrap_or(bytes.len());
    let wt_str = std::str::from_utf8(&bytes[..start_digit]).ok()?;
    let pos_str = std::str::from_utf8(&bytes[start_digit..end_digit]).ok()?;
    let mut_str = std::str::from_utf8(&bytes[end_digit..]).ok()?;
    let pos: usize = pos_str.parse().ok()?;
    let wt_aa = wt_str.chars().next()?;
    let mut_aa = mut_str.chars().next()?;

    // Var = any substitution
    let any_mut = mut_str == "VAR";

    for &(ref_pos, ref_aa, query_aa) in col_map {
        if ref_pos == pos && ref_aa.to_ascii_uppercase() == wt_aa {
            let q_upper = query_aa.to_ascii_uppercase();
            if any_mut && q_upper != wt_aa {
                return Some(format!("{wt_aa}{pos}{query_aa}"));
            } else if !any_mut && q_upper == mut_aa && q_upper != '-' {
                return Some(snp.to_string());
            }
        }
    }
    None
}
