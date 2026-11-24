-- Adds Protein.Search_Mode: the search mode (fast, balanced, deep; config key mode, --mode) a
-- protein was analysed in. protCheck matches stored proteins only within the run's mode, so each
-- mode gets its own Protein rows and with them its own alignments and annotations.
--
-- The rows already stored were computed with the settings of deep (expansion_max_seqs 1000,
-- expansion_max_new_hits_per_db 2000) and are marked so; a NULL mode is read as deep as well.
-- Without the column only deep runs are possible (see repairDB.has_search_mode_column).
--
-- Run against an existing database, then add_session_search_mode.sql (the sessions' mode):
--   mysql -u <user> -p <dbname> < add_search_mode.sql

ALTER TABLE `Protein` ADD COLUMN `Search_Mode` varchar(16) DEFAULT NULL;
UPDATE `Protein` SET `Search_Mode` = 'deep' WHERE `Search_Mode` IS NULL;
