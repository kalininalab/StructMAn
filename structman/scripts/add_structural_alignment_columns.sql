-- Adds the columns of the structural alignment (foldseek/lolalign_stage.py) to Alignment_N:
--   Method        0: sequence alignment (Needleman-Wunsch), 1: LoLalign through the query model
--   Struct_Score  LoLalign's normalized LoL score of query model and structure (higher is better)
--   Struct_Prob   LoLalign's homology probability
--   Struct_LDDT   LDDT of the structural alignment
--   Struct_TM     TM-score of the structural alignment, normalized by its length
-- The Struct_ columns are NULL for sequence alignments.
--
-- There is no backfill: rows written before this change keep NULL in all five. Without these
-- columns the pipeline writes its rows without them (see repairDB.has_structural_alignment_columns).
--
-- Run against an existing database:
--   mysql -u <user> -p <dbname> < add_structural_alignment_columns.sql

ALTER TABLE `Alignment_0` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_1` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_2` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_3` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_4` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_5` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_6` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_7` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_8` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_9` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_10` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_11` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_12` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_13` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_14` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_15` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_16` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_17` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_18` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
ALTER TABLE `Alignment_19` ADD COLUMN `Method` tinyint UNSIGNED DEFAULT NULL, ADD COLUMN `Struct_Score` float DEFAULT NULL, ADD COLUMN `Struct_Prob` float DEFAULT NULL, ADD COLUMN `Struct_LDDT` float DEFAULT NULL, ADD COLUMN `Struct_TM` float DEFAULT NULL;
