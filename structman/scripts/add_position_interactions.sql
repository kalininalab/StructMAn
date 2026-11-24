-- Adds the two columns of the ranked interacting positions (position_interactions.py):
--   Structure_N.Interaction_Graph_Data  per analysed chain the weighted residue graph taken
--                                       from its RIN (side-chain interactions, homomer copies
--                                       folded onto the chain, ligand/metal/ion bridges)
--   Position_N.Interacting_Positions    per position the up to 20 other positions of its
--                                       protein, ranked by BFS level and path strength, as
--                                       internal position ids (100 * Position_Id + db_nr)
--
-- There is no backfill: structures annotated before this change keep a NULL graph (a
-- position then falls back to the next structure that has one), and positions classified
-- before it keep a NULL list. Without these columns the pipeline skips the feature (see
-- repairDB.has_position_interaction_columns).
--
-- Run against an existing database:
--   mysql -u <user> -p <dbname> < add_position_interactions.sql

ALTER TABLE `Structure_0` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_1` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_2` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_3` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_4` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_5` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_6` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_7` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_8` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_9` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_10` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_11` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_12` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_13` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_14` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_15` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_16` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_17` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_18` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;
ALTER TABLE `Structure_19` ADD COLUMN `Interaction_Graph_Data` longblob DEFAULT NULL;

ALTER TABLE `Position_0` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_1` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_2` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_3` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_4` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_5` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_6` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_7` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_8` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_9` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_10` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_11` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_12` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_13` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_14` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_15` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_16` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_17` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_18` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
ALTER TABLE `Position_19` ADD COLUMN `Interacting_Positions` BLOB DEFAULT NULL;
