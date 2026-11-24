-- Adds Session.Search_Mode: the search mode (fast, balanced, deep) a session ran in. A stored
-- session is reused only by a run of the same input file in the same mode (database.getSessionId);
-- a run in another mode gets a session of its own and runs the pipeline.
--
-- A stored session gets the mode of its proteins: protCheck matches stored proteins only within the
-- run's mode, so all proteins of a session carry it. Needs Protein.Search_Mode, so run
-- add_search_mode.sql first. Sessions without proteins stay NULL (unknown) and match no mode.
-- Without this column, a database that has Protein.Search_Mode refuses to look up sessions.
--
-- Run against an existing database:
--   mysql -u <user> -p <dbname> < add_session_search_mode.sql

ALTER TABLE `Session` ADD COLUMN `Search_Mode` varchar(16) DEFAULT NULL;
UPDATE `Session` SET `Search_Mode` = (
    SELECT `Protein`.`Search_Mode`
    FROM `RS_Protein_Session` JOIN `Protein` ON `Protein`.`Protein_Id` = `RS_Protein_Session`.`Protein`
    WHERE `RS_Protein_Session`.`Session` = `Session`.`Session_Id`
    LIMIT 1
) WHERE `Search_Mode` IS NULL;
