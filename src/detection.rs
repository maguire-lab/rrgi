use crate::models::{BlastHit, CardModel, KmaHit, MatchType, RgiHit, find_snps_in_alignment, parse_subject_id};

/// Apply homolog model detection rules to BLAST hits.
/// Returns best RgiHit per query (or None if no hit qualifies).
pub fn detect_homolog(
    hits: &[BlastHit],
    models: &std::collections::HashMap<String, CardModel>,
    include_loose: bool,
) -> Vec<RgiHit> {
    let mut results = Vec::new();
    // group hits by query
    let mut by_query: std::collections::HashMap<String, Vec<&BlastHit>> =
        std::collections::HashMap::new();
    for h in hits {
        by_query.entry(h.query_id.clone()).or_default().push(h);
    }
    for (query_id, qhits) in &by_query {
        // pick best bit_score hit per model
        let mut best: Option<(&BlastHit, &CardModel, MatchType)> = None;
        for h in qhits {
            let Some((model_id, _seq_id)) = parse_subject_id(&h.subject_id) else {
                continue
            };
            let Some(model) = models.get(model_id) else {
                continue
            };
            let cutoff = model.blastp_bit_score.unwrap_or(0.0);
            let match_type = classify_homolog(h, cutoff);
            if match_type == MatchType::Loose && !include_loose {
                continue;
            }
            if let Some((bh, _, bt)) = &best {
                if h.bit_score > bh.bit_score
                    || (h.bit_score == bh.bit_score && rank_match(&match_type) < rank_match(bt))
                {
                    best = Some((h, model, match_type));
                }
            } else {
                best = Some((h, model, match_type));
            }
        }
        if let Some((h, model, match_type)) = best {
            results.push(RgiHit {
                query_id: query_id.clone(),
                model_id: model.model_id.clone(),
                model_name: model.model_name.clone(),
                model_type: model.model_type.clone(),
                aro_accession: model.aro_accession.clone(),
                card_short_name: model.card_short_name.clone(),
                match_type,
                pct_identity: h.pct_identity,
                bit_score: h.bit_score,
                evalue: h.evalue,
                snps_in_best_hit: Vec::new(),
                drug_classes: model.drug_classes.clone(),
                gene_families: model.gene_families.clone(),
                resistance_mechanisms: model.resistance_mechanisms.clone(),
            });
        }
    }
    results
}

fn classify_homolog(h: &BlastHit, cutoff: f64) -> MatchType {
    // Perfect: 100% identity over full length of both query and reference
    if h.pct_identity == 100.0
        && h.alignment_length == h.query_length
        && h.alignment_length == h.subject_length
    {
        return MatchType::Perfect;
    }
    if h.bit_score >= cutoff {
        MatchType::Strict
    } else {
        MatchType::Loose
    }
}

/// Apply variant/overexpression model detection rules.
pub fn detect_variant(
    hits: &[BlastHit],
    models: &std::collections::HashMap<String, CardModel>,
    include_loose: bool,
) -> Vec<RgiHit> {
    let mut results = Vec::new();
    let mut by_query: std::collections::HashMap<String, Vec<&BlastHit>> =
        std::collections::HashMap::new();
    for h in hits {
        by_query.entry(h.query_id.clone()).or_default().push(h);
    }
    for (query_id, qhits) in &by_query {
        let mut best: Option<(RgiHit,)> = None;
        for h in qhits {
            let Some((model_id, _)) = parse_subject_id(&h.subject_id) else {
                continue
            };
            let Some(model) = models.get(model_id) else {
                continue
            };
            let cutoff = model.blastp_bit_score.unwrap_or(0.0);
            let above = h.bit_score >= cutoff;
            if !above && !include_loose {
                continue;
            }
            // must contain at least one curated SNP unless it's an overexpression model
            // (overexpression: wild-type presence alone is a Strict hit above cutoff)
            let is_overexpression = model.model_type == crate::models::MODEL_OVEREXPRESSION;
            let snps_found = find_snps_in_alignment(
                &model.snps,
                &h.query_seq,
                &h.subject_seq,
                h.subject_start,
            );
            let qualifies = is_overexpression || !snps_found.is_empty();
            if !qualifies {
                continue;
            }
            // Nudge: a below-cutoff hit that carries a curated SNP is promoted to Strict
            // (mirrors RGI's --include_nudge behaviour for variant models).
            let match_type = if above || !snps_found.is_empty() {
                MatchType::Strict
            } else {
                MatchType::Loose
            };
            // perfect: overexpression + 100% identity full length
            let match_type = if is_overexpression
                && h.pct_identity == 100.0
                && h.alignment_length == h.query_length
                && h.alignment_length == h.subject_length
            {
                MatchType::Perfect
            } else {
                match_type
            };

            let candidate = RgiHit {
                query_id: query_id.clone(),
                model_id: model.model_id.clone(),
                model_name: model.model_name.clone(),
                model_type: model.model_type.clone(),
                aro_accession: model.aro_accession.clone(),
                card_short_name: model.card_short_name.clone(),
                match_type,
                pct_identity: h.pct_identity,
                bit_score: h.bit_score,
                evalue: h.evalue,
                snps_in_best_hit: snps_found,
                drug_classes: model.drug_classes.clone(),
                gene_families: model.gene_families.clone(),
                resistance_mechanisms: model.resistance_mechanisms.clone(),
            };
            if let Some(ref existing) = best {
                if candidate.bit_score > existing.0.bit_score {
                    best = Some((candidate,));
                }
            } else {
                best = Some((candidate,));
            }
        }
        if let Some((hit,)) = best {
            results.push(hit);
        }
    }
    results
}

/// Apply rRNA model detection rules (BLASTN, nucleotide SNPs).
pub fn detect_rrna(
    hits: &[BlastHit],
    models: &std::collections::HashMap<String, CardModel>,
    include_loose: bool,
) -> Vec<RgiHit> {
    // rRNA BLAST: query = genome contigs, subject = rRNA DB (model_id|seq_id)
    let mut results = Vec::new();
    let mut by_query: std::collections::HashMap<String, Vec<&BlastHit>> =
        std::collections::HashMap::new();
    for h in hits {
        by_query.entry(h.query_id.clone()).or_default().push(h);
    }
    for (query_id, qhits) in &by_query {
        let mut best: Option<(RgiHit,)> = None;
        for h in qhits {
            let Some((model_id, _)) = parse_subject_id(&h.subject_id) else {
                continue
            };
            let Some(model) = models.get(model_id) else {
                continue
            };
            let cutoff = model.blastn_bit_score.unwrap_or(0.0);
            let above = h.bit_score >= cutoff;
            if !above && !include_loose {
                continue;
            }
            let snps_found = find_snps_in_alignment(
                &model.snps,
                &h.query_seq,
                &h.subject_seq,
                h.subject_start,
            );
            if snps_found.is_empty() {
                continue;
            }
            let match_type = if above { MatchType::Strict } else { MatchType::Loose };
            let candidate = RgiHit {
                query_id: query_id.clone(),
                model_id: model.model_id.clone(),
                model_name: model.model_name.clone(),
                model_type: model.model_type.clone(),
                aro_accession: model.aro_accession.clone(),
                card_short_name: model.card_short_name.clone(),
                match_type,
                pct_identity: h.pct_identity,
                bit_score: h.bit_score,
                evalue: h.evalue,
                snps_in_best_hit: snps_found,
                drug_classes: model.drug_classes.clone(),
                gene_families: model.gene_families.clone(),
                resistance_mechanisms: model.resistance_mechanisms.clone(),
            };
            if let Some(ref existing) = best {
                if candidate.bit_score > existing.0.bit_score {
                    best = Some((candidate,));
                }
            } else {
                best = Some((candidate,));
            }
        }
        if let Some((hit,)) = best {
            results.push(hit);
        }
    }
    results
}

/// Parse KMA .res file and return hits
pub fn parse_kma_results(res_path: &std::path::Path) -> Vec<KmaHit> {
    let Ok(text) = std::fs::read_to_string(res_path) else {
        return Vec::new();
    };
    let mut hits = Vec::new();
    for line in text.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 7 {
            continue;
        }
        let Ok(score) = cols[1].trim().parse::<f64>() else { continue };
        let Ok(pct_id) = cols[4].trim().parse::<f64>() else { continue };
        let Ok(depth) = cols[3].trim().parse::<f64>() else { continue };
        let Ok(query_cov) = cols[5].trim().parse::<f64>() else { continue };
        let Ok(template_cov) = cols[6].trim().parse::<f64>() else { continue };
        hits.push(KmaHit {
            template_id: cols[0].trim().to_string(),
            query_id: String::new(),
            score,
            pct_identity: pct_id,
            depth,
            query_coverage: query_cov,
            template_coverage: template_cov,
        });
    }
    hits
}

/// Apply model rules to KMA hits
pub fn detect_kma(
    hits: &[KmaHit],
    models: &std::collections::HashMap<String, CardModel>,
    include_loose: bool,
) -> Vec<RgiHit> {
    let mut results = Vec::new();
    for h in hits {
        let Some((model_id, _)) = parse_subject_id(&h.template_id) else {
            continue
        };
        let Some(model) = models.get(model_id) else {
            continue
        };
        // For reads we use coverage and identity thresholds
        // Strict: ≥90% identity and ≥90% coverage
        // Loose: ≥70% identity or include_loose
        let strict = h.pct_identity >= 90.0 && h.template_coverage >= 90.0;
        let loose = h.pct_identity >= 70.0;
        if !strict && (!loose || !include_loose) {
            continue;
        }
        let match_type = if strict { MatchType::Strict } else { MatchType::Loose };
        results.push(RgiHit {
            query_id: h.template_id.clone(),
            model_id: model.model_id.clone(),
            model_name: model.model_name.clone(),
            model_type: model.model_type.clone(),
            aro_accession: model.aro_accession.clone(),
            card_short_name: model.card_short_name.clone(),
            match_type,
            pct_identity: h.pct_identity,
            bit_score: h.score,
            evalue: 0.0,
            snps_in_best_hit: Vec::new(),
            drug_classes: model.drug_classes.clone(),
            gene_families: model.gene_families.clone(),
            resistance_mechanisms: model.resistance_mechanisms.clone(),
        });
    }
    results
}

fn rank_match(m: &MatchType) -> u8 {
    match m {
        MatchType::Perfect => 0,
        MatchType::Strict => 1,
        MatchType::Loose => 2,
    }
}
