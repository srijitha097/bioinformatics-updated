-- Retained cells, matched TCR barcodes and cells assigned to clones per sample
SELECT s.sample_id, s.rna_gsm, s.tcr_gsm, COUNT(c.cell_id) AS retained_cells,
       COALESCE(SUM(c.tcr_matched), 0) AS tcr_matched_cells,
       COUNT(c.clone_id) AS clonal_cells
FROM sample s LEFT JOIN cell c USING (sample_id)
GROUP BY s.sample_id ORDER BY s.sample_id;

-- Largest sample-local clonotypes
SELECT sample_id, clone_id, cell_count FROM clonotype
ORDER BY cell_count DESC, sample_id, clone_id LIMIT 20;

-- Cluster distribution across deposited CAR fractions
SELECT c.leiden, s.car_status, COUNT(*) AS cells
FROM cell c JOIN sample s USING (sample_id)
GROUP BY c.leiden, s.car_status ORDER BY CAST(c.leiden AS INTEGER), s.car_status;
