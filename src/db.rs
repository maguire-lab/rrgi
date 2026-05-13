use anyhow::{Context, Result};
use rusqlite::{Connection, params};
use std::path::Path;

use crate::models::CardModel;

pub struct Db {
    pub conn: Connection,
}

impl Db {
    pub fn open(path: &Path) -> Result<Self> {
        let conn = Connection::open(path)
            .with_context(|| format!("opening database at {}", path.display()))?;
        conn.execute_batch("PRAGMA journal_mode=WAL; PRAGMA synchronous=NORMAL;")?;
        Ok(Self { conn })
    }

    pub fn create_schema(&self) -> Result<()> {
        self.conn.execute_batch(
            "
            CREATE TABLE IF NOT EXISTS meta (
                key   TEXT PRIMARY KEY,
                value TEXT NOT NULL
            );

            CREATE TABLE IF NOT EXISTS models (
                model_id            TEXT PRIMARY KEY,
                model_name          TEXT NOT NULL,
                model_type          TEXT NOT NULL,
                model_type_id       TEXT NOT NULL,
                aro_accession       TEXT NOT NULL,
                aro_name            TEXT NOT NULL,
                card_short_name     TEXT NOT NULL,
                blastp_bit_score    REAL,
                blastn_bit_score    REAL
            );

            CREATE TABLE IF NOT EXISTS snps (
                id       INTEGER PRIMARY KEY AUTOINCREMENT,
                model_id TEXT NOT NULL REFERENCES models(model_id),
                snp      TEXT NOT NULL
            );

            CREATE TABLE IF NOT EXISTS sequences (
                seq_id              TEXT NOT NULL,
                model_id            TEXT NOT NULL REFERENCES models(model_id),
                protein_accession   TEXT,
                protein_sequence    TEXT,
                dna_accession       TEXT,
                dna_sequence        TEXT,
                PRIMARY KEY (seq_id, model_id)
            );

            CREATE TABLE IF NOT EXISTS aro_categories (
                id                      INTEGER PRIMARY KEY AUTOINCREMENT,
                model_id                TEXT NOT NULL REFERENCES models(model_id),
                category_aro_cvterm_id  TEXT NOT NULL,
                category_aro_name       TEXT NOT NULL,
                category_aro_class_name TEXT NOT NULL
            );

            CREATE INDEX IF NOT EXISTS idx_seq_model ON sequences(model_id);
            CREATE INDEX IF NOT EXISTS idx_snp_model ON snps(model_id);
            CREATE INDEX IF NOT EXISTS idx_cat_model ON aro_categories(model_id);
            ",
        )?;
        Ok(())
    }

    pub fn set_meta(&self, key: &str, value: &str) -> Result<()> {
        self.conn.execute(
            "INSERT OR REPLACE INTO meta (key, value) VALUES (?1, ?2)",
            params![key, value],
        )?;
        Ok(())
    }

    pub fn get_meta(&self, key: &str) -> Result<Option<String>> {
        let mut stmt = self
            .conn
            .prepare("SELECT value FROM meta WHERE key = ?1")?;
        let mut rows = stmt.query(params![key])?;
        if let Some(row) = rows.next()? {
            Ok(Some(row.get(0)?))
        } else {
            Ok(None)
        }
    }

    pub fn insert_models(&self, models: &[CardModel]) -> Result<()> {
        let tx = self.conn.unchecked_transaction()?;
        for m in models {
            tx.execute(
                "INSERT OR REPLACE INTO models
                 (model_id, model_name, model_type, model_type_id, aro_accession,
                  aro_name, card_short_name, blastp_bit_score, blastn_bit_score)
                 VALUES (?1,?2,?3,?4,?5,?6,?7,?8,?9)",
                params![
                    m.model_id,
                    m.model_name,
                    m.model_type,
                    m.model_type_id,
                    m.aro_accession,
                    m.aro_name,
                    m.card_short_name,
                    m.blastp_bit_score,
                    m.blastn_bit_score,
                ],
            )?;

            for snp in &m.snps {
                tx.execute(
                    "INSERT INTO snps (model_id, snp) VALUES (?1, ?2)",
                    params![m.model_id, snp],
                )?;
            }

            for seq in &m.sequences {
                tx.execute(
                    "INSERT OR REPLACE INTO sequences
                     (seq_id, model_id, protein_accession, protein_sequence,
                      dna_accession, dna_sequence)
                     VALUES (?1,?2,?3,?4,?5,?6)",
                    params![
                        seq.seq_id,
                        seq.model_id,
                        seq.protein_accession,
                        seq.protein_sequence,
                        seq.dna_accession,
                        seq.dna_sequence,
                    ],
                )?;
            }

            for family in &m.gene_families {
                tx.execute(
                    "INSERT INTO aro_categories (model_id, category_aro_cvterm_id,
                     category_aro_name, category_aro_class_name)
                     VALUES (?1, '', ?2, 'AMR Gene Family')",
                    params![m.model_id, family],
                )?;
            }
            for drug in &m.drug_classes {
                tx.execute(
                    "INSERT INTO aro_categories (model_id, category_aro_cvterm_id,
                     category_aro_name, category_aro_class_name)
                     VALUES (?1, '', ?2, 'Drug Class')",
                    params![m.model_id, drug],
                )?;
            }
            for mech in &m.resistance_mechanisms {
                tx.execute(
                    "INSERT INTO aro_categories (model_id, category_aro_cvterm_id,
                     category_aro_name, category_aro_class_name)
                     VALUES (?1, '', ?2, 'Resistance Mechanism')",
                    params![m.model_id, mech],
                )?;
            }
        }
        tx.commit()?;
        Ok(())
    }

    //pub fn load_model(&self, model_id: &str) -> Result<Option<CardModel>> {
    //    let mut stmt = self.conn.prepare(
    //        "SELECT model_id, model_name, model_type, model_type_id, aro_accession,
    //                aro_name, card_short_name, blastp_bit_score, blastn_bit_score
    //         FROM models WHERE model_id = ?1",
    //    )?;
    //    let mut rows = stmt.query(params![model_id])?;
    //    let Some(row) = rows.next()? else {
    //        return Ok(None);
    //    };
    //    let mut m = self.row_to_model(row)?;
    //    self.load_model_extras(&mut m)?;
    //    Ok(Some(m))
    //}

    fn row_to_model(&self, row: &rusqlite::Row<'_>) -> Result<CardModel> {
        Ok(CardModel {
            model_id: row.get(0)?,
            model_name: row.get(1)?,
            model_type: row.get(2)?,
            model_type_id: row.get(3)?,
            aro_accession: row.get(4)?,
            aro_name: row.get(5)?,
            card_short_name: row.get(6)?,
            blastp_bit_score: row.get(7)?,
            blastn_bit_score: row.get(8)?,
            snps: Vec::new(),
            sequences: Vec::new(),
            drug_classes: Vec::new(),
            gene_families: Vec::new(),
            resistance_mechanisms: Vec::new(),
        })
    }

    fn load_model_extras(&self, m: &mut CardModel) -> Result<()> {
        // SNPs
        let mut stmt = self
            .conn
            .prepare("SELECT snp FROM snps WHERE model_id = ?1")?;
        let mut rows = stmt.query(params![m.model_id])?;
        while let Some(row) = rows.next()? {
            m.snps.push(row.get(0)?);
        }

        // sequences
        let mut stmt = self.conn.prepare(
            "SELECT seq_id, model_id, protein_accession, protein_sequence,
                    dna_accession, dna_sequence
             FROM sequences WHERE model_id = ?1",
        )?;
        let mut rows = stmt.query(params![m.model_id])?;
        while let Some(row) = rows.next()? {
            m.sequences.push(crate::models::CardSequence {
                seq_id: row.get(0)?,
                model_id: row.get(1)?,
                protein_accession: row.get(2)?,
                protein_sequence: row.get(3)?,
                dna_accession: row.get(4)?,
                dna_sequence: row.get(5)?,
            });
        }

        // categories
        let mut stmt = self.conn.prepare(
            "SELECT category_aro_name, category_aro_class_name
             FROM aro_categories WHERE model_id = ?1",
        )?;
        let mut rows = stmt.query(params![m.model_id])?;
        while let Some(row) = rows.next()? {
            let name: String = row.get(0)?;
            let class: String = row.get(1)?;
            match class.as_str() {
                "AMR Gene Family" => m.gene_families.push(name),
                "Drug Class" | "Antibiotic" => m.drug_classes.push(name),
                "Resistance Mechanism" => m.resistance_mechanisms.push(name),
                _ => {}
            }
        }
        Ok(())
    }

    /// Load all models of given type_ids
    pub fn load_models_by_type(&self, type_ids: &[&str]) -> Result<Vec<CardModel>> {
        let placeholders: Vec<String> = (1..=type_ids.len()).map(|i| format!("?{i}")).collect();
        let sql = format!(
            "SELECT model_id, model_name, model_type, model_type_id, aro_accession,
                    aro_name, card_short_name, blastp_bit_score, blastn_bit_score
             FROM models WHERE model_type IN ({})",
            placeholders.join(",")
        );
        let mut stmt = self.conn.prepare(&sql)?;
        let params_vec: Vec<&dyn rusqlite::ToSql> =
            type_ids.iter().map(|s| s as &dyn rusqlite::ToSql).collect();
        let mut rows = stmt.query(params_vec.as_slice())?;
        let mut models = Vec::new();
        while let Some(row) = rows.next()? {
            let mut m = self.row_to_model(row)?;
            self.load_model_extras(&mut m)?;
            models.push(m);
        }
        Ok(models)
    }
}
