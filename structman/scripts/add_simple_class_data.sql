-- Adds two columns introduced in StructMAn 2.4.0:
--   Structure_N.Simple_Class_Data  (alignment matrix output)
--   Protein.Sequence_Hash          (sequence based protein identity)
--
-- The identifier columns that complete the "one sequence, one protein" change live in
-- add_protein_identifiers.sql, so each migration can be run exactly once.
--
-- Structure_N.Residue_Data holds the full encoded residue matrix of a chain. The
-- simple structural classification is not one of its columns - every reader
-- recomputes it from the side chain RSA and the interaction profile. Simple_Class_Data
-- stores that classification as one int8 code per residue, in the same row order,
-- so the alignment matrix output (--fetch_alignments) can read it without pulling
-- the ~780 byte per residue matrix.
--
-- There is no backfill: rows annotated before this change keep a NULL here and are
-- rendered as having no classification. Re-annotate a structure to populate it.
--
-- Run against an existing database:
--   mysql -u <user> -p <dbname> < add_simple_class_data.sql

ALTER TABLE `Structure_0` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_1` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_2` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_3` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_4` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_5` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_6` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_7` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_8` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_9` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_10` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_11` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_12` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_13` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_14` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_15` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_16` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_17` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_18` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_19` ADD COLUMN `Simple_Class_Data` longblob DEFAULT NULL;

-- Protein.Sequence_Hash: CRC32 of the protein's amino acid sequence, written in the
-- same UPDATE as Sequence so the two can never disagree. protCheck buckets proteins by
-- this value to find duplicate sequences without comparing every pair; collisions are
-- expected at 32 bits and are resolved by comparing the sequences themselves. Indexed
-- because it is looked up by value, unlike Interface.Hash.
--
-- No backfill here either: rows written before this column keep NULL, and protCheck
-- hashes their Sequence on the fly so deduplication still works against them.
ALTER TABLE `Protein` ADD COLUMN `Sequence_Hash` int(10) UNSIGNED DEFAULT NULL;
ALTER TABLE `Protein` ADD KEY `Sequence_Hash` (`Sequence_Hash`);
