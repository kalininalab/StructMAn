-- Adds Protein.Redundancy_Clusters: per protein the fused structure ids of its annotations and of
-- their redundancy cluster heads (lib/redundancy.py, pack_clusters), written by the classification.
-- output/alignments.py writes alignments/<protein>.nr.tsv from it, with the cluster heads only.
--
-- There is no backfill: proteins classified before this change keep NULL and get no .nr.tsv.
-- Without the column the clusters are computed but not stored (see
-- repairDB.has_redundancy_clusters_column).
--
-- Run against an existing database:
--   mysql -u <user> -p <dbname> < add_redundancy_clusters.sql

ALTER TABLE `Protein` ADD COLUMN `Redundancy_Clusters` longblob DEFAULT NULL;
