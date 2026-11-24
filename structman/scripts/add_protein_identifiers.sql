-- One sequence, one protein entry (StructMAn 2.4.0).
--
-- The amino acid sequence is the identity of a protein, so identical sequences collapse
-- into a single row. Every identifier that named that sequence is kept instead of being
-- discarded: one joined, alphabetically sorted string per identifier kind.
--
-- Run after add_simple_class_data.sql, against an existing database:
--   mysql -u <user> -p <dbname> < add_protein_identifiers.sql

-- Uniprot_Ac and Uniprot_Id now hold a set rather than a single value. RefSeq_Ids is
-- already text and needs no change.
ALTER TABLE `Protein` MODIFY `Uniprot_Ac` varchar(255) DEFAULT NULL;
ALTER TABLE `Protein` MODIFY `Uniprot_Id` varchar(255) DEFAULT NULL;

ALTER TABLE `Protein` ADD COLUMN `Ensembl_Ids` text;
ALTER TABLE `Protein` ADD COLUMN `PDB_Ids` text;
ALTER TABLE `Protein` ADD COLUMN `Other_Ids` text;

-- Identity is the sequence now. On joined identifier strings this unique key is
-- meaningless, and it is actively harmful: inserts run as INSERT IGNORE, so a collision
-- silently drops the row and the protein never receives a database id.
ALTER TABLE `Protein` DROP INDEX `Name`;

-- Input_Id holds every input identifier that fused onto one sequence.
ALTER TABLE `RS_Protein_Session` MODIFY `Input_Id` text;
