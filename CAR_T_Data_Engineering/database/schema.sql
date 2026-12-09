PRAGMA foreign_keys = ON;
CREATE TABLE ontology (
    term_id TEXT PRIMARY KEY,
    label TEXT NOT NULL,
    version TEXT NOT NULL,
    iri TEXT NOT NULL
);
CREATE TABLE sample (
    sample_id TEXT PRIMARY KEY,
    patient_id TEXT NOT NULL,
    timepoint TEXT NOT NULL CHECK(timepoint IN ('infusion', 'peak')),
    car_status TEXT NOT NULL CHECK(car_status IN ('neg', 'pos')),
    rna_gsm TEXT NOT NULL UNIQUE,
    tcr_gsm TEXT NOT NULL UNIQUE,
    rna_title TEXT NOT NULL,
    tcr_title TEXT NOT NULL,
    cell_type_source TEXT NOT NULL,
    cell_ontology_id TEXT NOT NULL REFERENCES ontology(term_id),
    UNIQUE(patient_id, timepoint, car_status)
);
CREATE TABLE clonotype (
    sample_id TEXT NOT NULL REFERENCES sample(sample_id),
    clone_id TEXT NOT NULL,
    cell_count INTEGER NOT NULL CHECK(cell_count > 0),
    PRIMARY KEY(sample_id, clone_id)
);
CREATE TABLE cell (
    cell_id TEXT PRIMARY KEY,
    sample_id TEXT NOT NULL REFERENCES sample(sample_id),
    barcode TEXT NOT NULL,
    leiden TEXT NOT NULL,
    total_counts INTEGER NOT NULL CHECK(total_counts >= 0),
    n_genes_by_counts INTEGER NOT NULL CHECK(n_genes_by_counts >= 0),
    pct_counts_mt REAL NOT NULL CHECK(pct_counts_mt BETWEEN 0 AND 100.001),
    tcr_matched INTEGER NOT NULL CHECK(tcr_matched IN (0, 1)),
    chain_pairing TEXT,
    clone_id TEXT,
    CHECK(tcr_matched OR clone_id IS NULL),
    UNIQUE(sample_id, barcode),
    FOREIGN KEY(sample_id, clone_id) REFERENCES clonotype(sample_id, clone_id)
);
CREATE INDEX cell_cluster_idx ON cell(leiden);
