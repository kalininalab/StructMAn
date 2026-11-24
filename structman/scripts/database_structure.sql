-- phpMyAdmin SQL Dump
-- version 4.9.1
-- https://www.phpmyadmin.net/
--
-- Host: wibi-guardian.helmholtz-hzi.de
-- Erstellungszeit: 25. Jan 2021 um 12:39
-- Server-Version: 10.1.48-MariaDB
-- PHP-Version: 7.0.33

SET SQL_MODE = "NO_AUTO_VALUE_ON_ZERO";
SET AUTOCOMMIT = 0;
START TRANSACTION;
SET time_zone = "+00:00";


/*!40101 SET @OLD_CHARACTER_SET_CLIENT=@@CHARACTER_SET_CLIENT */;
/*!40101 SET @OLD_CHARACTER_SET_RESULTS=@@CHARACTER_SET_RESULTS */;
/*!40101 SET @OLD_COLLATION_CONNECTION=@@COLLATION_CONNECTION */;
/*!40101 SET NAMES utf8mb4 */;

--
-- Datenbank: `agress_structman_test_3`
--
USE ; -- has to be replaced
-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Alignment`
--

CREATE TABLE `Alignment_0` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------


CREATE TABLE `Alignment_1` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_2` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_3` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_4` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_5` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_6` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_7` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_8` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_9` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Alignment_10` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------


CREATE TABLE `Alignment_11` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_12` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_13` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_14` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_15` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_16` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_17` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_18` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

CREATE TABLE `Alignment_19` (
  `Protein` int(11) UNSIGNED NOT NULL,
  `Structure` int(11) UNSIGNED NOT NULL,
  `Sequence_Identity` float DEFAULT NULL,
  `Coverage` float DEFAULT NULL,
  `Alignment` BLOB(65535) DEFAULT NULL,
  `Backmap` BLOB(65535) DEFAULT NULL,
  `Method` tinyint UNSIGNED DEFAULT NULL,
  `Struct_Score` float DEFAULT NULL,
  `Struct_Prob` float DEFAULT NULL,
  `Struct_LDDT` float DEFAULT NULL,
  `Struct_TM` float DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


-- --------------------------------------------------------
--
-- Tabellenstruktur für Tabelle `Complex`
--

CREATE TABLE `Complex` (
  `Complex_Id` int(11) UNSIGNED NOT NULL,   
  `PDB` varchar(64) NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Chains` text,
  `Homooligomers` text,
  `Chaintypes` mediumblob,
  `Chain_Origins` mediumblob,
  `Profiles` BLOB(65535) DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Interface`
--

CREATE TABLE `Interface` (
  `Interface_Id` int(11) UNSIGNED NOT NULL,
  `Protein` int(10) UNSIGNED NOT NULL,
  `Structure_Recommendation` varchar(128) NOT NULL,
  `Hash` bigint(20) UNSIGNED NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_0`
--

CREATE TABLE `Protein_Protein_Interaction_0` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_1`
--

CREATE TABLE `Protein_Protein_Interaction_1` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_2`
--

CREATE TABLE `Protein_Protein_Interaction_2` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_3`
--

CREATE TABLE `Protein_Protein_Interaction_3` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_4`
--

CREATE TABLE `Protein_Protein_Interaction_4` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_5`
--

CREATE TABLE `Protein_Protein_Interaction_5` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_6`
--

CREATE TABLE `Protein_Protein_Interaction_6` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_7`
--

CREATE TABLE `Protein_Protein_Interaction_7` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_8`
--

CREATE TABLE `Protein_Protein_Interaction_8` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_9`
--

CREATE TABLE `Protein_Protein_Interaction_9` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------


CREATE TABLE `Protein_Protein_Interaction_10` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_1`
--

CREATE TABLE `Protein_Protein_Interaction_11` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_2`
--

CREATE TABLE `Protein_Protein_Interaction_12` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_3`
--

CREATE TABLE `Protein_Protein_Interaction_13` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_4`
--

CREATE TABLE `Protein_Protein_Interaction_14` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_5`
--

CREATE TABLE `Protein_Protein_Interaction_15` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_6`
--

CREATE TABLE `Protein_Protein_Interaction_16` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_7`
--

CREATE TABLE `Protein_Protein_Interaction_17` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_8`
--

CREATE TABLE `Protein_Protein_Interaction_18` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein_Protein_Interaction_9`
--

CREATE TABLE `Protein_Protein_Interaction_19` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain_A` varchar(32) DEFAULT NULL,
  `Chain_B` varchar(32) DEFAULT NULL,
  `Interaction_Score` float DEFAULT NULL,
  `Pos_Pos_Data` mediumblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Protein`
--

CREATE TABLE `Protein` (
  `Protein_Id` int(10) UNSIGNED NOT NULL,
  `Gene` int(10) UNSIGNED DEFAULT NULL,
  `Primary_Protein_Id` varchar(255) DEFAULT NULL,
  `Uniprot_Ac` varchar(255) DEFAULT NULL,
  `RefSeq_Ids` text,
  `Uniprot_Id` varchar(255) DEFAULT NULL,
  `Mutant_Type` varchar(32) DEFAULT NULL,
  `Mutant_Positions` text,
  `Original_Session` int(11) DEFAULT NULL,
  `Error_Code` int(11) DEFAULT NULL,
  `Error` varchar(255) DEFAULT NULL,
  `Sequence` text,
  `Species` varchar(255) DEFAULT NULL,
  `Sequence_Hash` int(10) UNSIGNED DEFAULT NULL,
  `Ensembl_Ids` text,
  `PDB_Ids` text,
  `Other_Ids` text,
  `Redundancy_Clusters` longblob DEFAULT NULL,
  `Search_Mode` varchar(16) DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Gene`
--

CREATE TABLE `Gene` (
  `Gene_Id` int(10) UNSIGNED NOT NULL,
  `Primary_Gene_Id` varchar(255) DEFAULT NULL,
  `Gene_Name` varchar(255) DEFAULT NULL,  
  `Species` varchar(255) DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `GO_Term`
--

CREATE TABLE `GO_Term` (
  `GO_Term_Id` int(11) NOT NULL,
  `Name` tinytext NOT NULL,
  `Id` varchar(64) NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Indel`
--

CREATE TABLE `Indel` (
  `Indel_Id` int(10) UNSIGNED NOT NULL,
  `Wildtype_Protein` int(10) UNSIGNED NOT NULL,
  `Mutant_Protein` int(10) UNSIGNED,
  `Indel_Notation` text COLLATE utf8_unicode_ci NOT NULL,
  `Analysis_Results` varbinary(8000) DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=utf8 COLLATE=utf8_unicode_ci;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Ligand`
--

CREATE TABLE `Ligand` (
  `Ligand_Id` int(11) NOT NULL,
  `Name` varchar(12) NOT NULL,
  `Smiles` text NOT NULL,
  `Inchi` text NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Position`
--

CREATE TABLE `Position_0` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_1` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_2` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_3` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_4` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_5` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_6` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_7` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_8` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_9` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_10` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_11` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_12` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_13` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_14` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_15` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_16` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_17` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_18` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


CREATE TABLE `Position_19` (
  `Position_Id` int(11) NOT NULL,
  `Position_Number` int(7) DEFAULT NULL,
  `Residue_Id` varchar(8) DEFAULT NULL,
  `Wildtype_Residue` char(1) DEFAULT NULL,
  `Protein` int(10) UNSIGNED DEFAULT NULL,
  `Recommended_Structure_Data` varbinary(512) DEFAULT NULL,
  `Position_Data` BLOB(65535) DEFAULT NULL,
  `Interacting_Positions` BLOB DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `SNV`
--

CREATE TABLE `SNV` (
  `SNV_Id` int(11) NOT NULL,
  `Position` int(11) NOT NULL,
  `New_AA` char(1) NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Multi_Mutation`
--

CREATE TABLE `Multi_Mutation` (
  `Multi_Mutation_Id` int(11) NOT NULL,
  `SNVs` varchar(256) DEFAULT NULL,
  `Indels` varchar(256) DEFAULT NULL,
  `Wildtype_Protein` int(10) UNSIGNED NOT NULL,
  `Mutant_Protein` int(10) UNSIGNED DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Pathway`
--

CREATE TABLE `Pathway` (
  `Pathway_Id` int(11) NOT NULL,
  `Reactome_Id` varchar(32) NOT NULL,
  `Name` varchar(255) NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_Protein_GO_Term`
--

CREATE TABLE `RS_Protein_GO_Term` (
  `Protein` int(10) UNSIGNED NOT NULL,
  `GO_Term` int(11) NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_Isoform`
--

CREATE TABLE `RS_Isoform` (
  `Protein_A` int(10) UNSIGNED NOT NULL,
  `Protein_B` int(10) UNSIGNED NOT NULL,
  `Gene` int(10) UNSIGNED NOT NULL,
  `Session` int(11) NOT NULL,
  `Multi_Mutation` int(11) NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_Protein_Pathway`
--

CREATE TABLE `RS_Protein_Pathway` (
  `Protein` int(10) UNSIGNED NOT NULL,
  `Pathway` int(11) NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_Protein_Session`
--

CREATE TABLE `RS_Protein_Session` (
  `Protein` int(10) UNSIGNED NOT NULL,
  `Session` int(11) NOT NULL,
  `Input_Id` text,
  `Tags` mediumtext COLLATE utf8_unicode_ci
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

--
-- Tabellenstruktur für Tabelle `RS_Position_Interface`
--

CREATE TABLE `RS_Position_Interface` (
  `Interface` int(10) UNSIGNED NOT NULL,
  `Position` int(11) NOT NULL,
  `Recommended_Residue` varchar(128) DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;


-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_Indel_Session`
--

CREATE TABLE `RS_Indel_Session` (
  `Session` int(11) NOT NULL,
  `Indel` int(10) UNSIGNED NOT NULL,
  `Tags` mediumtext COLLATE utf8_unicode_ci
) ENGINE=InnoDB DEFAULT CHARSET=utf8 COLLATE=utf8_unicode_ci;

-- --------------------------------------------------------

--
-- Table structure for table `Database_Metadata`
--

CREATE TABLE `Database_Metadata` (
  `StructMAn_Version` varchar(32) COLLATE utf8_unicode_ci NOT NULL,
  `PPI_Feature` tinyint(1) NOT NULL
) ENGINE=InnoDB DEFAULT CHARSET=utf8 COLLATE=utf8_unicode_ci;

-- --------------------------------------------------------
--
-- Tabellenstruktur für Tabelle `RS_Multi_Mutation_Session`
--

CREATE TABLE `RS_Multi_Mutation_Session` (
  `Session` int(11) NOT NULL,
  `Multi_Mutation` int(11) NOT NULL,
  `Tags` mediumtext COLLATE utf8_unicode_ci,
  `Input_Id` text COLLATE utf8_unicode_ci
) ENGINE=InnoDB DEFAULT CHARSET=utf8 COLLATE=utf8_unicode_ci;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_Ligand_Structure`
--

CREATE TABLE `RS_Ligand_Structure` (
  `Ligand` int(11) NOT NULL,
  `Complex` int(11) UNSIGNED NOT NULL,
  `Chain` varchar(32) DEFAULT NULL,
  `Residue` varchar(16) DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_Position_Session`
--

CREATE TABLE `RS_Position_Session` (
  `Position` int(11) NOT NULL,
  `Session` int(11) NOT NULL,
  `Tag` mediumtext
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `RS_SNV_Session`
--

CREATE TABLE `RS_SNV_Session` (
  `SNV` int(11) NOT NULL,
  `Session` int(11) NOT NULL,
  `Tag` mediumtext,
  `Input_Id` text
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Session`
--

CREATE TABLE `Session` (
  `Session_Id` int(11) NOT NULL,
  `Input_File` varchar(255) NOT NULL,
  `Checksum` INT(4) UNSIGNED DEFAULT NULL,
  `Start` datetime NOT NULL,
  `End` datetime DEFAULT NULL,
  `Search_Mode` varchar(16) DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Tabellenstruktur für Tabelle `Structure`
--

CREATE TABLE `Structure_0` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_1` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_2` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_3` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_4` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_5` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_6` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_7` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_8` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_9` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_10` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_11` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_12` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_13` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_14` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_15` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_16` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_17` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_18` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

CREATE TABLE `Structure_19` (
  `Structure_Id` int(11) UNSIGNED NOT NULL,
  `PDB` varchar(64) NOT NULL,
  `Chain` varchar(32) NOT NULL,
  `Complex` int(10) UNSIGNED NOT NULL,
  `Resolution` float DEFAULT NULL,
  `Homooligomer` varchar(1024) DEFAULT NULL,
  `Parse_Data` longblob DEFAULT NULL,
  `Interacting_Residue_Data` longblob DEFAULT NULL,
  `Residue_Data` longblob DEFAULT NULL,
  `Simple_Class_Data` longblob DEFAULT NULL,
  `Interaction_Graph_Data` longblob DEFAULT NULL
) ENGINE=InnoDB DEFAULT CHARSET=latin1;

-- --------------------------------------------------------

--
-- Indizes der exportierten Tabellen
--

--
-- Indizes für die Tabelle `Alignment`
--
ALTER TABLE `Alignment_0`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_1`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_2`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_3`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_4`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_5`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_6`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_7`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_8`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_9`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_10`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_11`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_12`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_13`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_14`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_15`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_16`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_17`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_18`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);

ALTER TABLE `Alignment_19`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Structure` (`Structure`);  
--
-- Indizes für die Tabelle `Complex`
--
ALTER TABLE `Complex`
  ADD PRIMARY KEY (`Complex_Id`),
  ADD KEY `PDB` (`PDB`);

--
-- Indizes für die Tabelle `Protein`
--
ALTER TABLE `Protein`
  ADD PRIMARY KEY (`Protein_Id`),
  ADD KEY `Sequence_Hash` (`Sequence_Hash`),
  ADD KEY `Gene` (`Gene`),
  ADD KEY `Uniprot_Ac` (`Uniprot_Ac`);

--
-- Indizes für die Tabelle `Gene`
--
ALTER TABLE `Gene`
  ADD PRIMARY KEY (`Gene_Id`);

--
-- Indizes für die Tabelle `Interface`
--
ALTER TABLE `Interface`
  ADD PRIMARY KEY (`Interface_Id`),
  ADD KEY `Protein` (`Protein`);

--
-- Indizes für die Tabelle `Protein_Protein_Interaction`
--
ALTER TABLE `Protein_Protein_Interaction_0`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_1`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_2`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_3`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_4`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_5`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_6`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_7`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_8`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_9`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_10`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_11`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_12`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_13`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_14`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_15`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_16`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_17`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_18`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);

ALTER TABLE `Protein_Protein_Interaction_19`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`);
--
-- Indizes für die Tabelle `GO_Term`
--
ALTER TABLE `GO_Term`
  ADD PRIMARY KEY (`GO_Term_Id`),
  ADD UNIQUE KEY `Id` (`Id`) USING BTREE;

--
-- Indizes für die Tabelle `Indel`
--
ALTER TABLE `Indel`
  ADD PRIMARY KEY (`Indel_Id`),
  ADD KEY `Mutant_Protein` (`Mutant_Protein`),
  ADD KEY `Wildtype_Protein` (`Wildtype_Protein`);

--
-- Indizes für die Tabelle `Multi_Mutation`
--
ALTER TABLE `Multi_Mutation`
  ADD PRIMARY KEY (`Multi_Mutation_Id`),
  ADD KEY `Mutant_Protein` (`Mutant_Protein`),
  ADD KEY `Wildtype_Protein` (`Wildtype_Protein`);

--
-- Indizes für die Tabelle `SNV`
--
ALTER TABLE `SNV`
  ADD PRIMARY KEY (`SNV_Id`),
  ADD KEY `Position` (`Position`);

--
-- Indizes für die Tabelle `Ligand`
--
ALTER TABLE `Ligand`
  ADD PRIMARY KEY (`Ligand_Id`);

--
-- Indizes für die Tabelle `Position`
--
ALTER TABLE `Position_0`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_1`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_2`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_3`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_4`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_5`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_6`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_7`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_8`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_9`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_10`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_11`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`); 

ALTER TABLE `Position_12`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_13`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_14`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_15`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_16`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_17`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_18`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);

ALTER TABLE `Position_19`
  ADD PRIMARY KEY (`Position_Id`),
  ADD KEY `Protein` (`Protein`);  

--
-- Indizes für die Tabelle `Pathway`
--
ALTER TABLE `Pathway`
  ADD PRIMARY KEY (`Pathway_Id`);

--
-- Indizes für die Tabelle `RS_Protein_GO_Term`
--
ALTER TABLE `RS_Protein_GO_Term`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `GO_Term` (`GO_Term`);

--
-- Indizes für die Tabelle `RS_Isoform`
--
ALTER TABLE `RS_Isoform`
  ADD KEY `Protein_A` (`Protein_A`),
  ADD KEY `Protein_B` (`Protein_B`),
  ADD KEY `Gene` (`Gene`),
  ADD KEY `Session` (`Session`),
  ADD KEY `Multi_Mutation` (`Multi_Mutation`);

--
-- Indizes für die Tabelle `RS_Protein_Pathway`
--
ALTER TABLE `RS_Protein_Pathway`
  ADD KEY `Protein` (`Protein`),
  ADD KEY `Pathway` (`Pathway`);

--
-- Indizes für die Tabelle `RS_Protein_Session`
--
ALTER TABLE `RS_Protein_Session`
  ADD KEY `Protein` (`Protein`,`Session`),
  ADD KEY `Session` (`Session`);

--
-- Indizes für die Tabelle `RS_Indel_Session`
--
ALTER TABLE `RS_Indel_Session`
  ADD KEY `Indel` (`Indel`),
  ADD KEY `Session` (`Session`);

--
-- Indizes für die Tabelle `RS_Multi_Mutation_Session`
--
ALTER TABLE `RS_Multi_Mutation_Session`
  ADD KEY `Multi_Mutation` (`Multi_Mutation`),
  ADD KEY `Session` (`Session`);

--
-- Indizes für die Tabelle `RS_Ligand_Structure`
--
ALTER TABLE `RS_Ligand_Structure`
  ADD KEY `Ligand` (`Ligand`,`Complex`),
  ADD KEY `RS_Ligand_Structure_ibfk_2` (`Complex`);

--
-- Indizes für die Tabelle `RS_Position_Session`
--
ALTER TABLE `RS_Position_Session`
  ADD KEY `Position` (`Position`),
  ADD KEY `Session` (`Session`);

--
-- Indizes für die Tabelle `RS_Position_Interface`
--
ALTER TABLE `RS_Position_Interface`
  ADD KEY `Position` (`Position`),
  ADD KEY `Interface` (`Interface`);


--
-- Indizes für die Tabelle `RS_SNV_Session`
--
ALTER TABLE `RS_SNV_Session`
  ADD KEY `SNV` (`SNV`),
  ADD KEY `Session` (`Session`);

--
-- Indizes für die Tabelle `Session`
--
ALTER TABLE `Session`
  ADD PRIMARY KEY (`Session_Id`);

--
-- Indizes für die Tabelle `Structure`
--
ALTER TABLE `Structure_0`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_1`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_2`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_3`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_4`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_5`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_6`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_7`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_8`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_9`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_10`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_11`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_12`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_13`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_14`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_15`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_16`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_17`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_18`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);

ALTER TABLE `Structure_19`
  ADD PRIMARY KEY (`Structure_Id`),
  ADD KEY `PDB` (`PDB`);
--
-- AUTO_INCREMENT für exportierte Tabellen
--

--
-- AUTO_INCREMENT für Tabelle `Complex`
--
ALTER TABLE `Complex`
  MODIFY `Complex_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Protein`
--
ALTER TABLE `Protein`
  MODIFY `Protein_Id` int(10) UNSIGNED NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Gene`
--
ALTER TABLE `Gene`
  MODIFY `Gene_Id` int(10) UNSIGNED NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Interface`
--
ALTER TABLE `Interface`
  MODIFY `Interface_Id` int(10) UNSIGNED NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `GO_Term`
--
ALTER TABLE `GO_Term`
  MODIFY `GO_Term_Id` int(11) NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Indel`
--
ALTER TABLE `Indel`
  MODIFY `Indel_Id` int(10) UNSIGNED NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Multi_Mutation`
--
ALTER TABLE `Multi_Mutation`
  MODIFY `Multi_Mutation_Id` int(11) NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Ligand`
--
ALTER TABLE `Ligand`
  MODIFY `Ligand_Id` int(11) NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Position`
--
ALTER TABLE `Position_0`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_1`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_2`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_3`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_4`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_5`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_6`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_7`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_8`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_9`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_10`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_11`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_12`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_13`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_14`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_15`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_16`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_17`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_18`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;

ALTER TABLE `Position_19`
  MODIFY `Position_Id` int(11) NOT NULL AUTO_INCREMENT;


--
-- AUTO_INCREMENT für Tabelle `SNV`
--
ALTER TABLE `SNV`
  MODIFY `SNV_Id` int(11) NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Pathway`
--
ALTER TABLE `Pathway`
  MODIFY `Pathway_Id` int(11) NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Session`
--
ALTER TABLE `Session`
  MODIFY `Session_Id` int(11) NOT NULL AUTO_INCREMENT;

--
-- AUTO_INCREMENT für Tabelle `Structure`
--
ALTER TABLE `Structure_0`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_1`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_2`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_3`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_4`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_5`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_6`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_7`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_8`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_9`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_10`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_11`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_12`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_13`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_14`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_15`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_16`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_17`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_18`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

ALTER TABLE `Structure_19`
  MODIFY `Structure_Id` int(11) UNSIGNED NOT NULL AUTO_INCREMENT;

--
-- Constraints der exportierten Tabellen
--

--
-- Constraints der Tabelle `Alignment`
--
ALTER TABLE `Alignment_0`
  ADD CONSTRAINT `Alignment_0_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_1`
  ADD CONSTRAINT `Alignment_1_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_2`
  ADD CONSTRAINT `Alignment_2_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_3`
  ADD CONSTRAINT `Alignment_3_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_4`
  ADD CONSTRAINT `Alignment_4_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_5`
  ADD CONSTRAINT `Alignment_5_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_6`
  ADD CONSTRAINT `Alignment_6_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_7`
  ADD CONSTRAINT `Alignment_7_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_8`
  ADD CONSTRAINT `Alignment_8_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_9`
  ADD CONSTRAINT `Alignment_9_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_10`
  ADD CONSTRAINT `Alignment_10_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_11`
  ADD CONSTRAINT `Alignment_11_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_12`
  ADD CONSTRAINT `Alignment_12_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_13`
  ADD CONSTRAINT `Alignment_13_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_14`
  ADD CONSTRAINT `Alignment_14_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_15`
  ADD CONSTRAINT `Alignment_15_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_16`
  ADD CONSTRAINT `Alignment_16_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_17`
  ADD CONSTRAINT `Alignment_17_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_18`
  ADD CONSTRAINT `Alignment_18_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Alignment_19`
  ADD CONSTRAINT `Alignment_19_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `Protein`
--
ALTER TABLE `Protein`
  ADD CONSTRAINT `Protein_ibfk_1` FOREIGN KEY (`Gene`) REFERENCES `Gene` (`Gene_Id`) ON DELETE CASCADE ON UPDATE CASCADE;


--
-- Constraints der Tabelle `Protein_Protein_Interaction_0`
--
ALTER TABLE `Protein_Protein_Interaction_0`
  ADD CONSTRAINT `Interface_A_0_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_0_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_1`
  ADD CONSTRAINT `Interface_A_1_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_1_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_2`
  ADD CONSTRAINT `Interface_A_2_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_2_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_3`
  ADD CONSTRAINT `Interface_A_3_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_3_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_4`
  ADD CONSTRAINT `Interface_A_4_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_4_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_5`
  ADD CONSTRAINT `Interface_A_5_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_5_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_6`
  ADD CONSTRAINT `Interface_A_6_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_6_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_7`
  ADD CONSTRAINT `Interface_A_7_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_7_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_8`
  ADD CONSTRAINT `Interface_A_8_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_8_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_9`
  ADD CONSTRAINT `Interface_A_9_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_9_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_10`
  ADD CONSTRAINT `Interface_A_10_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_10_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_11`
  ADD CONSTRAINT `Interface_A_11_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_11_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_12`
  ADD CONSTRAINT `Interface_A_12_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_12_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_13`
  ADD CONSTRAINT `Interface_A_13_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_13_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_14`
  ADD CONSTRAINT `Interface_A_14_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_14_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_15`
  ADD CONSTRAINT `Interface_A_15_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_15_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_16`
  ADD CONSTRAINT `Interface_A_16_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_16_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_17`
  ADD CONSTRAINT `Interface_A_17_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_17_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_18`
  ADD CONSTRAINT `Interface_A_18_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_18_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Protein_Protein_Interaction_19`
  ADD CONSTRAINT `Interface_A_19_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Interface_B_19_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `Indel`
--
ALTER TABLE `Indel`
  ADD CONSTRAINT `Indel_ibfk_1` FOREIGN KEY (`Mutant_Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Indel_ibfk_2` FOREIGN KEY (`Wildtype_Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `Multi_Mutation`
--
ALTER TABLE `Multi_Mutation`
  ADD CONSTRAINT `Multi_Mutation_ibfk_1` FOREIGN KEY (`Mutant_Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `Multi_Mutation_ibfk_2` FOREIGN KEY (`Wildtype_Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `Position`
--
ALTER TABLE `Position_0`
  ADD CONSTRAINT `Position_0_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_1`
  ADD CONSTRAINT `Position_1_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_2`
  ADD CONSTRAINT `Position_2_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_3`
  ADD CONSTRAINT `Position_3_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_4`
  ADD CONSTRAINT `Position_4_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_5`
  ADD CONSTRAINT `Position_5_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_6`
  ADD CONSTRAINT `Position_6_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_7`
  ADD CONSTRAINT `Position_7_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_8`
  ADD CONSTRAINT `Position_8_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_9`
  ADD CONSTRAINT `Position_9_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_10`
  ADD CONSTRAINT `Position_10_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_11`
  ADD CONSTRAINT `Position_11_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_12`
  ADD CONSTRAINT `Position_12_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_13`
  ADD CONSTRAINT `Position_13_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_14`
  ADD CONSTRAINT `Position_14_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_15`
  ADD CONSTRAINT `Position_15_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_16`
  ADD CONSTRAINT `Position_16_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_17`
  ADD CONSTRAINT `Position_17_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_18`
  ADD CONSTRAINT `Position_18_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

ALTER TABLE `Position_19`
  ADD CONSTRAINT `Position_19_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `Interface`
--
ALTER TABLE `Interface`
  ADD CONSTRAINT `Interface_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;


--
-- Constraints der Tabelle `RS_Protein_GO_Term`
--
ALTER TABLE `RS_Protein_GO_Term`
  ADD CONSTRAINT `RS_Protein_GO_Term_ibfk_1` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Protein_GO_Term_ibfk_2` FOREIGN KEY (`GO_Term`) REFERENCES `GO_Term` (`GO_Term_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_Isoform`
--
ALTER TABLE `RS_Isoform`
  ADD CONSTRAINT `RS_Isoform_ibfk_1` FOREIGN KEY (`Protein_A`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Isoform_ibfk_2` FOREIGN KEY (`Protein_B`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Isoform_ibfk_3` FOREIGN KEY (`Gene`) REFERENCES `Gene` (`Gene_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Isoform_ibfk_4` FOREIGN KEY (`Session`) REFERENCES `Session` (`Session_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Isoform_ibfk_5` FOREIGN KEY (`Multi_Mutation`) REFERENCES `Multi_Mutation` (`Multi_Mutation_Id`) ON DELETE CASCADE ON UPDATE CASCADE;


--
-- Constraints der Tabelle `RS_Protein_Pathway`
--
ALTER TABLE `RS_Protein_Pathway`
  ADD CONSTRAINT `RS_Protein_Pathway_ibfk_1` FOREIGN KEY (`Pathway`) REFERENCES `Pathway` (`Pathway_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Protein_Pathway_ibfk_2` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_Protein_Session`
--
ALTER TABLE `RS_Protein_Session`
  ADD CONSTRAINT `RS_Protein_Session_ibfk_1` FOREIGN KEY (`Session`) REFERENCES `Session` (`Session_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Protein_Session_ibfk_2` FOREIGN KEY (`Protein`) REFERENCES `Protein` (`Protein_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_Indel_Session`
--
ALTER TABLE `RS_Indel_Session`
  ADD CONSTRAINT `RS_Indel_Session_ibfk_1` FOREIGN KEY (`Indel`) REFERENCES `Indel` (`Indel_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Indel_Session_ibfk_2` FOREIGN KEY (`Session`) REFERENCES `Session` (`Session_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_Indel_Session`
--
ALTER TABLE `RS_Multi_Mutation_Session`
  ADD CONSTRAINT `RS_Multi_Mutation_Session_ibfk_1` FOREIGN KEY (`Multi_Mutation`) REFERENCES `Multi_Mutation` (`Multi_Mutation_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Multi_Mutation_Session_ibfk_2` FOREIGN KEY (`Session`) REFERENCES `Session` (`Session_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_Ligand_Structure`
--
ALTER TABLE `RS_Ligand_Structure`
  ADD CONSTRAINT `RS_Ligand_Structure_ibfk_1` FOREIGN KEY (`Ligand`) REFERENCES `Ligand` (`Ligand_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_Ligand_Structure_ibfk_2` FOREIGN KEY (`Complex`) REFERENCES `Complex` (`Complex_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_Position_Session`
--
ALTER TABLE `RS_Position_Session`
  ADD CONSTRAINT `RS_Position_Session_ibfk_2` FOREIGN KEY (`Session`) REFERENCES `Session` (`Session_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_Position_Interface`
--
ALTER TABLE `RS_Position_Interface`
  ADD CONSTRAINT `RS_Position_Interface_ibfk_2` FOREIGN KEY (`Interface`) REFERENCES `Interface` (`Interface_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

--
-- Constraints der Tabelle `RS_SNV_Session`
--
ALTER TABLE `RS_SNV_Session`
  ADD CONSTRAINT `RS_SNV_Session_ibfk_1` FOREIGN KEY (`SNV`) REFERENCES `SNV` (`SNV_Id`) ON DELETE CASCADE ON UPDATE CASCADE,
  ADD CONSTRAINT `RS_SNV_Session_ibfk_2` FOREIGN KEY (`Session`) REFERENCES `Session` (`Session_Id`) ON DELETE CASCADE ON UPDATE CASCADE;

COMMIT;

/*!40101 SET CHARACTER_SET_CLIENT=@OLD_CHARACTER_SET_CLIENT */;
/*!40101 SET CHARACTER_SET_RESULTS=@OLD_CHARACTER_SET_RESULTS */;
/*!40101 SET COLLATION_CONNECTION=@OLD_COLLATION_CONNECTION */;
