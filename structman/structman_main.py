#!/usr/bin/python3
# This is the wrapper script, including and automatizing all functions StructMAn has to offer

import getopt
import os
import shutil
import resource
import sys
import time
import logging
from datetime import datetime

import ray

# if running as script, add local structman package to path
if __name__ == "__main__":
    sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(os.path.realpath(__file__)))))

from structman.lib import repairDB, serializedPipeline, searchLargeStructures
from structman.lib.output import output
from structman.lib.output import retrieveStructures
from structman.lib.output import genes as genes_out_package
from structman.lib.database import database
from structman.scripts import update
from structman.base_utils.base_utils import resolve_path, set_modeller_key
from structman.base_utils.config_class import Config, SEARCH_MODES, output_name

# Check if autopep8 is installed for developers. Disable warning for end users by utilizing conda environment variable `STRUCTMAN_WARN`
try:
    if os.environ.get('STRUCTMAN_WARN', 'yes') != 'no':
        import autopep8
except ImportError:
    print("Autopep8 is not installed. For developers, please set up autopep8 git hooks according to the internal wiki")
    user_input = input("If you are not a developer, please input `x` to disable this message and re-activate your conda environment.\n>>> ")
    if user_input.lower().startswith('x'):
        env_path = os.path.join(os.environ['CONDA_PREFIX'], 'etc/conda/')
        os.makedirs(os.path.join(env_path, 'activate.d'), exist_ok=True)
        os.makedirs(os.path.join(env_path, 'deactivate.d'), exist_ok=True)
        with open(os.path.join(env_path, 'activate.d', 'env_vars.sh'), 'a') as file:
            file.write('export STRUCTMAN_WARN=no\n')
        with open(os.path.join(env_path, 'deactivate.d', 'env_vars.sh'), 'a') as file:
            file.write('unset STRUCTMAN_WARN\n')

# Output utilities of the PDB format pipeline that have no mmCIF counterpart: the full
# annotation table (FAT, and suggest, which builds it first), the residue level PPI
# network (PPI) and the mass modelling (MM).
UNAVAILABLE_OUT_UTIL_MODES = ('suggest', 'FAT', 'PPI', 'MM')

def limit_memory(soft_limit):
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(resource.RLIMIT_AS, (soft_limit, hard))

def main(infiles, out_folder, config):
    # resource.setrlimit(resource.RLIMIT_AS,(6442450944,8589934592))
    # resource.setrlimit(resource.RLIMIT_AS,(442450944,589934592))
    if config.verbosity < 8:
        numba_logger = logging.getLogger('numba')
        numba_logger.setLevel(logging.WARNING)
    fl_logger = logging.getLogger('filelock')
    fl_logger.setLevel(logging.WARNING)
    for infile in infiles:
        if not os.path.exists(out_folder):
            os.makedirs(out_folder)

        trunk, infilename = os.path.split(infile)

        session_name = infilename.rsplit('.', 1)[0]

        outpath = os.path.join(out_folder, session_name)

        if not os.path.exists(outpath):
            os.makedirs(outpath)

        config.outpath = outpath

        main_logger = logging.getLogger(__name__)

        time_stamp = str(datetime.now()).replace(' ','_')

        log_file = f'{config.outpath}/{output_name("main_log", config.search_mode)}_verbosity_{config.verbosity}_{time_stamp}.log'
        logging.basicConfig(filename=log_file, encoding='utf-8', level=logging.DEBUG)

        config.logfile = log_file
        config.logger = main_logger
        config.logger.addHandler(logging.FileHandler(log_file, mode='a'))

        print(f'Command will be written to: {log_file}')

        if isinstance(infile, str):
            if config.verbosity >= 1:
                print('Processing file: ', infile)
            # check if the infile got already processed
            session_id = database.getSessionId(infile, config)

            # create the output folder
            if infilename[-6:] == '.fasta':
                config.fasta_input = True

            if out_folder is None:
                out_folder = resolve_path(os.path.join(trunk, "Output"))
        else:
            config.errorlog.add_error(f'Invalid input file path: {infile}')

        

        # run the main pipeline
        
        if session_id is None:
            session_id, config, main_returncode = serializedPipeline.main(infile, config)
        else:
            if config.verbosity >= 1:
                config.logger.info(f'{infile} is stored in session {session_id} (search mode {config.search_mode}): '
                                   'skipping the main pipeline, writing the output only')
            main_returncode = 0


        # run the output scripts
        #months = {1: 'Jan', 2: 'Feb', 3: 'Mar', 4: 'Apr', 5: 'May', 6: 'Jun', 7: 'Jul', 8: 'Aug', 9: 'Sep', 10: 'Oct', 11: 'Nov', 12: 'Dec'}
        #time_struct = time.gmtime()
        #year = str(time_struct[0])
        #month = months[time_struct[1]]
        #day = str(time_struct[2])
        #date = f"{day}{month}{year}"
        
        out_returncode = output.main(session_id, outpath, config)

        returncode = main_returncode | out_returncode

        # Both modes drop only the session bookkeeping: what a read_hybrid run computed -
        # proteins, positions, alignments, interfaces - stays for the runs after it.
        if config.read_only_mode or config.read_hybrid_mode:
            repairDB.remove_sessions(config)

        # serializedPipeline.main hands its running cluster to the output stage
        # instead of shutting it down in between, so the teardown belongs here, at
        # the end of the infile. The next infile cold starts its own cluster, the
        # way it did before. A no-op when ray was never started, which is every
        # read_only run (see ray_utils.parallel_db_access).
        ray.shutdown()

        # Only now is the pipeline's temp folder safe to remove. Ray workers inherit it
        # as their working directory (serializedPipeline.main chdirs into it before
        # ray_init), so it has to outlive both the output stage and the cluster.
        temp_folder = getattr(config, 'pipeline_temp_folder', None)
        if temp_folder is not None and os.path.isdir(temp_folder):
            try:
                shutil.rmtree(temp_folder)
            except OSError as err:
                config.logger.warning(f'Could not remove the temp folder {temp_folder}: {err}')
            config.pipeline_temp_folder = None

    return returncode

# needed for entry point in setup.py
def structman_cli():
    main_file_path = resolve_path(__file__)

    disclaimer = ''.join([

        ' .d8888b.  888                              888    888b     d888        d8888           .d8888b.       .d8888b. \n',
        'd88P  Y88b 888                              888    8888b   d8888       d88888          d88P  Y88b     d88P  Y88b\n',
        'Y88b.      888                              888    88888b.d88888      d88P888                 888     888    888\n',
        ' "Y888b.   888888 888d888 888  888  .d8888b 888888 888Y88888P888     d88P 888 88888b.       .d88P     888    888\n',
        '    "Y88b. 888    888P"   888  888 d88P"    888    888 Y888P 888    d88P  888 888 "88b  .od888P"      888    888\n',
        '      "888 888    888     888  888 888      888    888  Y8P  888   d88P   888 888  888 d88P"          888    888\n',
        'Y88b  d88P Y88b.  888     Y88b 888 Y88b.    Y88b.  888   "   888  d8888888888 888  888 888"       d8b Y88b  d88P\n',
        ' "Y8888P"   "Y888 888      "Y88888  "Y8888P  "Y888 888       888 d88P     888 888  888 888888888  Y8P  "Y8888P" \n',
        '\n',
        '                    ======================================\n',
        '                    |                                    |\n',
        '                    |  Usage: structman <-i input_file>  |\n',
        '                    |                                    |\n',
        '                    ======================================\n\n',

        'structman <command> -h prints the help of a command.\n\n',

        '#### Input: ####\n\n',
        '-i <input>                       an input file: .smlf (protein identifier and optional mutation per line), .vcf\n',
        '                                 (converted with ANNOVAR) or .fasta. A single protein can also be given directly,\n',
        '                                 e.g. structman -i P12345 A123B. An input already stored in the database (same file,\n',
        '                                 same --mode) skips the pipeline and only writes the output.\n',
        '                                 Without -i, every .smlf and .vcf file in /structman/input_data/ (container).\n\n',

        '#### Commands: ####\n\n',
        'database <command>               database utilities: create, reset, export, clone, repair a crashed run, ...\n',
        'config [<variable> <value>]      shows the config and tests the database connection, or sets a config variable\n',
        'update <commands>                builds and updates the local resources: PDB, search DBs, RIN DB, model DBs,\n',
        '                                 foldseek DBs\n',
        'out <command> -i <input>         additional outputs from a stored session: gene isoform scores, gene networks, ...\n',
        'show <id>                        interactive view (HTML) of the stored RIN of a PDB entry, e.g. structman show 1A04\n',
        'set_m_key <key>                  stores the MODELLER license key (needed for --model_indel_structures)\n',
        'dev                              options for debugging and development\n\n',

        '#### General options: ####\n\n',
        '-o <output_folder>               output folder. Default: <input folder>/Output; in the container /structman/results/;\n',
        '                                 for a single protein input the working directory.\n',
        '-c <config_file>                 config file. Default: the first config.txt or structman_config.txt found in the input\n',
        '                                 folder, the working directory, the structman repository, the structman package,\n',
        '                                 the home folder and /structman/resources/ (in this order).\n',
        '-n <threads>                     number of cores to use. Default: all available cores - 1.\n',
        '--verbosity <0-8>                amount of log messages. Default: verbosity of the config, else 1.\n',
        '                                 0: silence; 1: minimal progress reports; 2: more detailed progress reports and timings;\n',
        '                                 3 and greater are for debugging (see structman dev).\n',
        '-h, --help                       prints this help.\n\n',

        '#### Search and analysis: ####\n\n',
        '--mode <fast|balanced|deep>      depth of the structure search. Default: mode of the config, else balanced.\n',
        '                                 fast: MMseqs2 search only, no foldseek hit expansion.\n',
        '                                 balanced: expands the hits with foldseek (300 sequences per query, at most 500 new\n',
        '                                 hits per foldseek DB).\n',
        '                                 deep: as balanced, with 1000 sequences per query and 2000 new hits per foldseek DB.\n',
        '                                 Each mode stores its proteins and sessions separately in the database, and the output\n',
        '                                 files are named <input name>_<mode>.\n',
        '--only_snvs                      ignores the multi-mutations of the input (several mutations given for one protein\n',
        '                                 variant); only the single positions are analysed.\n',
        '--only_wt                        analyses the wildtype proteins only: no mutant proteins are built from the\n',
        '                                 multi-mutations and indels of the input.\n',
        '--model_indel_structures         builds MODELLER models of the mutant proteins of indels (needs set_m_key).\n',
        '                                 Default: model_indel_structures of the config, else off.\n',
        '--fast_pdb_annotation            faster run without the structure backmaps, and with them without the interface and\n',
        '                                 PPI features.\n',
        '--isolate_ppi                    the PPI output contains only interactions between proteins of the input.\n',
        '--get_msas                       also aligns the already stored proteins again, and fetches the MSAs of the AlphaFold\n',
        '                                 DB for the AlphaFold monomer models among their structures.\n\n',

        '#### Output: ####\n\n',
        '--fetch_alignments               also writes alignments_<mode>/: per protein a matrix of the alignments of all its\n',
        '                                 structures, plus a redundancy reduced version (.nr.tsv).\n',
        '--local_features <N>             also writes .expanded_features_N.tsv: every feature row followed by the features of\n',
        '                                 its first N interacting positions.\n',
        '--skip_main_output_generation    runs the pipeline and stores the results in the database, but does not write the\n',
        '                                 feature, classification, interface and PPI tables.\n\n',

        '#### Database: ####\n\n',
        '--dbname <name>                  uses the database <db_user_name>_<name> instead of db_name of the config (the prefix\n',
        '                                 is not added twice).\n',
        '--fdbname <name>                 uses the database <name>, exactly as given.\n',
        '--local_db <path>                SQLite database file, used when db_address of the config is "-".\n',
        '                                 Default: local_db_path of the config, else ./local_structman_database.db.\n',
        '--read_only                      writes nothing into the database: proteins not stored yet are left out, the output\n',
        '                                 is written for the stored ones only.\n',
        '--read_hybrid                    computes and stores new proteins like a normal run, but removes the session records\n',
        '                                 at the end, so the input is processed again by the next run.\n\n',

        '#### Local resources: ####\n\n',
        '--ignore_local_pdb               ignores the local PDB (pdb_path); structures are downloaded from the PDB.\n',
        '--ignore_local_rindb             ignores the local RIN database (rin_db_path); RINs are computed on the fly.\n',
        '--ignore_local_mapping_db        ignores the local mapping database; identifiers are mapped with the UniProt web\n',
        '                                 service.\n\n',

        '#### Resources and performance: ####\n\n',
        '--chunksize <N>                  proteins per batch. Inputs with more than 10 * N proteins are split into several\n',
        '                                 files that run one after the other. Default: calculated from RAM and cores.\n',
        '--mem_limit <fraction>           limits the address space of the process to this fraction of the RAM, e.g. 0.8.\n',
        '--ray_object_store_fraction <f>  fraction of the RAM for the ray object store, for this run (overrides the config;\n',
        '                                 capped by what /dev/shm can hold).\n\n',

        'Options of the commands only: -p (update, database export), --update_source (update), --target_db (database clone),\n',
        '--session_id, --from_protein_id, --apply (database repair), --target, --condition_1, --condition_2 (out).\n'
    ])

    update_util_disclaimer = ''.join([
        'Usage: structman update [commands] <-c config_file> <-p path_to_local_pdb> <--update_source folder>\n',
        'The update functionalities manage local database, that significantly increases the performance of StructMAn.\n',
        'They need a lot of disk space though. Thus the usage of local databases is only recommended when one wants to process larger inputs with StructMAn.\n'
        'Several commands can be given at once.\n\n'

        '#### Options: ####\n\n',

        '-p <path>                 path to the local instance of the PDB. Is written into the config as pdb_path. Needed only\n',
        '                          if pdb_path is not set in the config yet.\n',
        '--update_source <folder>  StructMAn source folder whose structman/resources receive the FASTA files of the search and\n',
        '                          model databases built here (for packaging them).\n\n',

        '#### Commands: ####\n\n',

        'pdb                       uses rsync to update all files of the local PDB that could potentially used by StructMAn.\n',
        '                          If the given path to the local PDB is empty, a large portion of the PDB will be downloaded,\n',
        '                          be sure that there is enought disk space available.\n',
        '                          Afterwards builds the search database (see search_db) and the AlphaFold model search database.\n\n',

        'search_db                 builds only the MMseqs2 search database of the PDB, from the mmCIF assemblies of the local PDB\n',
        '                          (<pdb_path>/data/assemblies/mmCIF), as pdb_assemblies_mmseqs2_search_db next to mmseqs2_db_path.\n',
        '                          No rsync, no model databases.\n\n',

        'check_search_db           installs the PDB assembly search database from the data release (see fetch_data), if it is missing.\n\n',

        'fetch_data                downloads the search data of installs without local databases from the StructMAn data release\n',
        '                          (Zenodo, or data_release_url of the config) and builds the search databases next to mmseqs2_db_path:\n',
        '                          the PDB assembly search database (~30 MB download). Add to it:\n',
        '                            pdb_foldseek   the foldseek DB of the PDB assemblies, for the hit expansion (~2 GB)\n',
        '                            afdb           the AlphaFold DB search database, homologous AlphaFold models (~1.5 GB)\n',
        '                            index          also build the MMseqs2 indexes (faster searches; 1.75 GB PDB, 38 GB AlphaFold DB)\n\n',

        'rindb                     calculates and stores the residue interaction network (RIN) of every mmCIF assembly of the local PDB\n',
        '                          (<pdb_path>/data/assemblies/mmCIF) into RINdb_assemblies next to rin_db_path. Incremental: only new\n',
        '                          and changed assemblies are computed. The first run takes hours and needs tens of GB of disk space.\n\n',

        'rindb_from_scratch        same as rindb, but recomputes every RIN.\n\n',

        'mapping_db                downloads protein identifier mapping information and sequences from UNIPROT.\n',
        '                          Builds a SQL database and removes the downloaded files again.\n',
        '                          Requires a configured SQL database server connection.\n',
        '                          Requires around 100Gb of temporal disk space and 35Gb of space on the SQL server.\n\n',

        'mapping_db_from_scratch   same as mapping_db but removes an existing instance of the mapping DB.\n\n',

        'mapping_db_keep_raw_files same as mapping_db but keeps the downloaded files.\n\n',

        'mapping_db_from_scratch_keep_raw\n',
        '                          mapping_db_from_scratch and mapping_db_keep_raw_files together.\n\n',

        'alphafold_db              downloads all available protein structures models created by alphafold stored at: https://alphafold.ebi.ac.uk/\n\n',

        'complex_model_db          downloads all available protein complex models created by the Cong lab stored at: https://conglab.swmed.edu/humanPPI/\n\n',

        'afdb_mmcif                converts the local AlphaFold models (path_to_model_db, newest version of each) to mmCIF, computes their RINs\n',
        '                          and stores both in the SQL database afdb_mmcif (default: <afdb>_mmcif). Writes the search database\n',
        '                          afdb_mmcif_mmseqs2_search_db next to mmseqs2_db_path. Incremental. The legacy databases are not touched.\n\n',
        'afdb_homo_mmcif           the same for the AlphaFold homodimers of the SQL database afdb_homo, into afdb_homo_mmcif.\n\n',
        'afdb_hetero_mmcif         the same for the AlphaFold heterodimers of afdb_hetero, into afdb_hetero_mmcif.\n\n',
        'complex_model_db_mmcif    the same for the complex models of complex_model_db_path, as files into <complex_model_db_path>_mmcif.\n\n',
        'model_dbs                 all four of the above.\n\n',
        'model_dbs_from_scratch    recomputes every model of the selected (default: all) model databases.\n\n',
        'foldseek_db               builds the foldseek databases the hit expansion searches (all five below), in\n',
        '                          <dirname(mmseqs2_db_path)>/foldseek/. Always a full rebuild; the old database stays until the new one\n',
        '                          is complete. Needs foldseek_path (a foldseek master build).\n',
        'foldseek_pdb              only the PDB assemblies (the chains of the MMseqs2 search DB; run search_db first).\n',
        'foldseek_afdb             only the AlphaFold monomers of afdb_mmcif (run afdb_mmcif first).\n',
        'foldseek_afdb_homo        only the AlphaFold homodimers of afdb_homo_mmcif.\n',
        'foldseek_afdb_hetero      only the AlphaFold heterodimers of afdb_hetero_mmcif.\n',
        'foldseek_complex_models   only the complex models of <complex_model_db_path>_mmcif.\n\n',
        '                          pdb, search_db and the model DB keywords above rebuild the matching foldseek DBs as well, after\n',
        '                          their sources (when foldseek_path is set), so the two stay in step.\n',
        'no_foldseek               leaves the foldseek DBs out of such an update.\n'
    ])

    config_util_disclaimer = ''.join([
        'Usage: structman config [command] [value] <-c config_file>\n',
        'The config commands enable the expansion of StructMAn by giving it access to additional functionalities, which are too large to be included by default or require an external license.\n\n',
        '#### Commands: ####\n\n',
        '(no command) :                                         prints the path and content of the config, and tests the connection to the database.\n\n',
        'set_local_pdb_path <path_to_local_pdb> :               enables the usage of a local instance of the PDB. If this is not available, StructMAn has to download all structural information from the web.\n\n',
        '<any config variable name> <any value> :               modifies any variable in the config file. Warning: does not check if given input makes sense.\n',
    ])

    database_util_disclaimer = ''.join([
        'Usage: structman database [command] <-c config_file> <--dbname name | --fdbname name>\n\n',
        '#### Commands: ####\n\n',
        'create <-i file.sql> :\n  creates an instance of the database (database name is taken from config file), from the schema of\n',
        '  StructMAn or from the given SQL file\n\n',
        'destroy :\n  completely removes the database (database name is taken from config file)\n\n',
        'reset :\n  deletes all content of the database\n\n',
        'clear :\n  deletes all content of the database, but keeps the results of all stored structures\n\n',
        'remove_sessions :\n  empties the Session and all RS_*_Session tables, so every input is processed again by its next run.\n',
        '  The stored proteins and structures stay.\n\n',
        'reduce -i <file> :\n  deletes all structures, complexes and residues except those of the PDB entries listed in the file\n',
        '  (first column, <PDB id>:<chain>)\n\n',
        'fix :\n  removes the structures that have no residues stored\n\n',
        'export -p <path_to_a_folder> :\n  exports the database to <folder>/<database name>.sql.gz (mysqldump)\n\n',
        'clone --target_db <name> :\n  copies the database into the database <name>\n\n',
        'clone_afdb --target_db <name> :\n  copies the AlphaFold model database (afdb of the config) into the database <name>\n\n',
        'clone_afdb_homo --target_db <name> :\n  the same for the AlphaFold homodimer database (afdb_homo of the config)\n\n',
        'clone_afdb_hetero --target_db <name> :\n  the same for the AlphaFold heterodimer database (afdb_hetero of the config)\n\n',
        'repair <-i input_file | --session_id S> <--from_protein_id N> <--apply> :\n',
        '  removes the proteins a crashed run left unfinished, so that rerunning the input computes them again\n',
        '  and reuses everything that finished. Only reports what it would remove unless --apply is given.\n',
        '  -i limits it to the session of that input file. --session_id limits it to the proteins session S\n',
        '  stored first, which still works once the session tables are truncated (without a matching session,\n',
        '  -i lists the session ids). --session_id and --from_protein_id also remove unfinished proteins of a\n',
        '  chunk that crashed before its alignments were written (both ids are in the main log).\n',
        '  --apply then truncates Session and all RS_*_Session tables (like remove_sessions), so every input\n',
        '  has to be rerun for its output. Do not run it while StructMAn uses the database.\n'
    ])

    out_util_disclaimer = ''.join([
        'Usage: structman out [command] -i <input_file> <-c config_file> <--mode mode> [options]\n',
        'Additional outputs from the stored session of an input file: the input has to be processed before, against the\n',
        'same database and with the same --mode. The files go into <input folder>/Output and are named <input name>_<mode>.\n\n',
        '#### Commands: ####\n\n',
        'GIS <--condition_1 tag> <--condition_2 tag> :\n',
        '  gene isoform scores: per gene, how much its isoforms of the input differ structurally from the wildtype isoform.\n',
        '  --condition_1 names the tag (<tag>=<value> in the input) that holds the isoform expression in the wildtype\n',
        '  condition, used to choose the wildtype isoform and weight the scores; --condition_2 the one of the disease condition.\n\n',
        'GIN <--condition_1 tag> <--condition_2 tag> :\n',
        '  gene-gene interaction network (.gml), from the PPI table of the main output and the gene isoform scores\n\n',
        'isoform_relations <--condition_1 tag> <--condition_2 tag> :\n',
        '  plots of the structural relations between the isoforms of each gene\n\n',
        'gene_report --target <gene id | file of gene ids> <--condition_1 tag> <--condition_2 tag> :\n',
        '  report on the isoforms and interactions of the given gene(s)\n\n',
        'getsubgraph -i <gene_gene_network.gml> --target <gene id> :\n',
        '  the part of a gene-gene network (from GIN) around the given gene, two interactions deep\n\n',
        'RAS :\n  all annotated structures: every structure annotated to a protein of the session, as .smlf\n\n',
        'LSS <--chunksize N> :\n',
        '  large structures: writes the PDB entries with more than N chains (limited to those listed in -i) into\n',
        '  ./large_structures_more_than_N_chains.smlf. Reads the PDB format files of the local PDB.\n\n',
        'Not available on mmCIF data: ' + ', '.join(UNAVAILABLE_OUT_UTIL_MODES) + '.\n'
    ])

    dev_util_disclaimer = ''.join([
        'Options for debugging and development (used together with the options of structman -h):\n\n',
        '--verbosity <3-8>                3: more time stamps; 4: subprocesses print as well, best redirect into a log file;\n',
        '                                 5-8: more and more debug prints.\n',
        '--printerrors                    prints error messages in the console instead of logging them. Warning messages\n',
        '                                 still go into the log.\n',
        '--printwarnings                  prints error and warning messages in the console instead of logging them.\n',
        '--restartlog                     wipes the log before starting the session.\n',
        '--ray_local_mode                 starts ray in local mode: all remote tasks run in the driver process, one after the\n',
        '                                 other, so that debuggers and prints work. Slow.\n'
    ])

    argv = sys.argv[1:]

    if len(argv) == 0:
        print(disclaimer)
        sys.exit(1)

    if argv[0] == 'dev':
        print(dev_util_disclaimer)
        sys.exit(0)

    database_util = False
    if argv[0] == 'database':
        database_util = True
        argv = argv[1:]

        possible_key_words = set(['reset', 'create', 'destroy', 'clear', 'export', 'reduce', 'remove_sessions', 'fix', 'clone', 'clone_afdb', 'clone_afdb_hetero', 'clone_afdb_homo', 'repair'])

        if len(argv) == 0 or argv[0] == '-h' or argv[0] == '--help':
            print(database_util_disclaimer)
            sys.exit(1)
        if argv[0] in possible_key_words:
            db_mode = argv[0]
            argv = argv[1:]
        else:
            print(database_util_disclaimer)
            sys.exit(1)
    else:
        db_mode = None

    # 'show' takes its own options (structman/scripts/showRin.py); only -c goes the usual way.
    show_util = False
    show_args = []
    if len(argv) > 0 and argv[0] == 'show':
        from structman.scripts import showRin
        show_util = True
        rest = argv[1:]
        if len(rest) == 0 or rest[0] in ('-h', '--help'):
            print(showRin.USAGE)
            sys.exit(1)
        argv = []
        pos = 0
        while pos < len(rest):
            if rest[pos] == '-c' and pos + 1 < len(rest):
                argv += rest[pos:pos + 2]
                pos += 2
            else:
                show_args.append(rest[pos])
                pos += 1

    update_util = False
    update_pdb = False
    update_rindb = False
    update_rindb_from_scratch = False
    update_mapping_db = False
    update_mapping_db_from_scratch = False
    update_mapping_db_keep_raw_files = False
    update_alphafold_db = False
    update_complex_model_db = False
    check_search_db = False
    update_search_db = False
    update_model_dbs = []
    model_dbs_from_scratch = False
    update_foldseek_dbs = []
    foldseek_follow = True
    fetch_data = []
    fetch_data_index = False

    if len(argv) > 0:
        if argv[0] == 'update':
            update_util = True
            argv = argv[1:]

            if len(argv) == 0 or argv[0] == '-h' or argv[0] == '--help':
                print(update_util_disclaimer)
                sys.exit(1)
            if 'pdb' in argv:
                update_pdb = True
            if 'rindb' in argv:
                update_rindb = True
            if 'rindb_from_scratch' in argv:
                update_rindb = True
                update_rindb_from_scratch = True
            if 'mapping_db' in argv:
                update_mapping_db = True
            if 'mapping_db_from_scratch' in argv:
                update_mapping_db = True
                update_mapping_db_from_scratch = True
            if 'mapping_db_keep_raw_files' in argv:
                update_mapping_db = True
                update_mapping_db_keep_raw_files = True
            if 'mapping_db_from_scratch_keep_raw' in argv:
                update_mapping_db = True
                update_mapping_db_from_scratch = True
                update_mapping_db_keep_raw_files = True
            if 'alphafold_db' in argv:
                update_alphafold_db = True
            if 'complex_model_db' in argv:
                update_complex_model_db = True
            if 'check_search_db' in argv:
                check_search_db = True
            if 'search_db' in argv:
                update_search_db = True
            for keyword, resource in (('afdb_mmcif', 'afdb'), ('afdb_homo_mmcif', 'afdb_homo'),
                                      ('afdb_hetero_mmcif', 'afdb_hetero'), ('complex_model_db_mmcif', 'complex_models')):
                if keyword in argv or 'model_dbs' in argv:
                    update_model_dbs.append(resource)
            if 'model_dbs_from_scratch' in argv:
                model_dbs_from_scratch = True
                if not update_model_dbs:
                    update_model_dbs = ['afdb', 'afdb_homo', 'afdb_hetero', 'complex_models']

            for keyword, resource in (('foldseek_pdb', 'pdb'), ('foldseek_afdb', 'afdb'), ('foldseek_afdb_homo', 'afdb_homo'),
                                      ('foldseek_afdb_hetero', 'afdb_hetero'), ('foldseek_complex_models', 'complex_models')):
                if keyword in argv or 'foldseek_db' in argv:
                    update_foldseek_dbs.append(resource)
            if 'no_foldseek' in argv:
                foldseek_follow = False
            if 'fetch_data' in argv:
                fetch_data = ['pdb'] + [part for part in ('pdb_foldseek', 'afdb') if part in argv]
                fetch_data_index = 'index' in argv

            if not (update_pdb or update_rindb or update_mapping_db or update_alphafold_db or check_search_db or update_complex_model_db or update_search_db or update_model_dbs or update_foldseek_dbs or fetch_data):
                print(update_util_disclaimer)
                sys.exit(1)

    configure_mode = False
    configure_help_mode = False
    if len(argv) > 0:
        if argv[0] == 'config':
            configure_mode = True
            argv = argv[1:]

            if len(argv) == 0 or argv[0] == '-h' or argv[0] == '--help':
                configure_help_mode = True
            else:
                conf_update_pdb_path = None

                config_variable_name = None

                if argv[0] == 'set_local_pdb_path':
                    if len(argv) == 1:
                        print(config_util_disclaimer)
                        sys.exit(1)
                    conf_update_pdb_path = argv[1]
                    if not os.path.exists(conf_update_pdb_path):
                        print('Did not found given path')
                        sys.exit(1)

                else:
                    if len(argv) == 1:
                        print(config_util_disclaimer)
                        sys.exit(1)
                    config_variable_name = argv[0]
                    config_variable_value = argv[1]

                argv = argv[2:]

    output_util = False

    if len(argv) > 0:
        if argv[0] == 'out':
            argv = argv[1:]
            possible_key_words = set(['suggest', 'PPI', 'LSS', 'FAT', 'MM', 'RAS', 'GIS', 'GIN', 'getsubgraph', 'isoform_relations', 'gene_report'])
            out_util_mode = None
            output_util = True
            if len(argv) > 0 and argv[0] in possible_key_words:
                out_util_mode = argv[0]
                argv = argv[1:]
            else:
                print(out_util_disclaimer)
                sys.exit(1)

    if len(argv) > 0:
        if argv[0] == 'set_m_key':
            if len(argv) != 2:
                print('Please provide the modeller key with "structman set_m_key [modeller key]"')
                sys.exit(1)
            modeller_key = argv[1]
            set_modeller_key(modeller_key)
            sys.exit(0)

    basic_util_mode = database_util or configure_mode or show_util
    util_mode = database_util or configure_mode or update_util or output_util or show_util

    # Custom single line input preparsing
    insert_flag_pos = None
    remove_args = []
    single_line_inputs = []
    for pos, arg in enumerate(argv):
        if insert_flag_pos is not None:
            # If the arg after the -i flag gives us a path, then it is not a single line input
            if pos == insert_flag_pos + 1:
                if os.path.exists(arg):
                    break
                else:
                    single_line_inputs.append(arg)
                    remove_args.append(insert_flag_pos)
                    remove_args.append(pos)
            else:
                if arg[0] == '-':
                    break
                else:
                    single_line_inputs.append(arg)
                    remove_args.append(pos)

        if arg == '-i':
            insert_flag_pos = pos
    # ignore --overwrrite by removing it, there will be a bug if someone combines single line input with overwrite
    possible_update_keywords = set([
        'pdb', 'rindb', 'rindb_from_scratch', 'mapping_db', 
        'mapping_db_from_scratch', 'mapping_db_keep_raw_files',
        'mapping_db_from_scratch_keep_raw', 'alphafold_db',
        'complex_model_db',
        'check_search_db', 'search_db',
        'afdb_mmcif', 'afdb_homo_mmcif', 'afdb_hetero_mmcif', 'complex_model_db_mmcif',
        'model_dbs', 'model_dbs_from_scratch',
        'foldseek_db', 'foldseek_pdb', 'foldseek_afdb', 'foldseek_afdb_homo', 'foldseek_afdb_hetero', 'foldseek_complex_models',
        'no_foldseek'
        ])
    if update_util:
        # Generic words, so only taken out of an update command line.
        possible_update_keywords.update(('fetch_data', 'pdb_foldseek', 'afdb', 'index'))
    for pos, arg in enumerate(argv):
        if arg == '--overwrite':
            remove_args.append(pos)
        if arg in possible_update_keywords:
            remove_args.append(pos)            

    remove_args.reverse()
    for pos in remove_args:
        del argv[pos]

    try:
        long_paras = [
            'help', 'verbosity=', 'printerrors', 'printwarnings', 'chunksize=',
            'dbname=', 'fdbname=', 'restartlog', 'only_snvs', 'only_wt', 'mem_limit=',
            'model_indel_structures', 'ignore_local_pdb', 'ignore_local_rindb', 'ignore_local_mapping_db',
            'skip_main_output_generation', 'ray_local_mode',
            'target=', 'update_source=', 'condition_1=', 'condition_2=',
            'local_db=', 'read_only', 'read_hybrid', 'fast_pdb_annotation', 'target_db=', 'get_msas',
            'isolate_ppi', 'fetch_alignments', 'ray_object_store_fraction=', 'apply', 'from_protein_id=', 'session_id=',
            'local_features=', 'mode='
        ]
        opts, args = getopt.getopt(argv, "c:i:n:o:hp:", long_paras)

    except getopt.GetoptError:
        print("Illegal Input\n\n", disclaimer)
        sys.exit(2)

    infile = ''
    config_path = ''
    num_of_cores = None
    outfolder = ''
    verbosity = None

    print_all_errors = False
    print_all_warns = False
    chunksize = None
    dbname = None
    force_db_name = False
    restartlog = False
    only_snvs = False
    only_wt = False
    model_indel_structures = None
    ignore_local_pdb = False
    ignore_local_rindb = False
    ignore_local_mapping_db = False
    skip_main_output_generation = False
    fetch_alignments = False
    local_features = None
    search_mode = None
    ray_object_store_fraction = None
    ray_local_mode = False
    condition_1_tag = None
    condition_2_tag = None
    target = None
    update_source = None
    local_db = None
    read_only = None
    read_hybrid = None
    fast_pdb_annotation = None
    target_db = None
    provide_msas = False
    isolate_ppi = False
    repair_apply = False
    from_protein_id = None
    repair_session_id = None

    '''
    #mmcif mode flag is added
    mmcif_mode = False
    '''
    minus_p_path = None  # different modes can use this way a path given with -p
    mem_limit = None

    for opt, arg in opts:
        if opt == '-c':
            config_path = arg
        if opt == '-i':
            infile = arg
        if opt == '-n':
            num_of_cores = int(arg)
        if opt == '-o':
            outfolder = arg
        if opt == '-p':
            minus_p_path = arg
            if not os.path.exists(minus_p_path):
                try:
                    os.makedirs(minus_p_path)
                except:
                    print('Did not found given path', minus_p_path)
                    sys.exit(1)

        if opt == '-h' or opt == '--help':
            print(disclaimer)
            sys.exit(0)

        if opt == '--verbosity':
            verbosity = int(arg)

        if opt == '--printerrors':
            print_all_errors = True

        if opt == '--printwarnings':
            print_all_warns = True

        if opt == '--chunksize':
            chunksize = int(arg)

        if opt == '--dbname':
            dbname = arg
        if opt == '--fdbname':
            force_db_name = True
            dbname = arg
        if opt == '--restartlog':
            restartlog = True
        '''
        #mmcif option added to call mmcif mode while calling structman
        if opt == '--mmcif':
            mmcif_mode = True
        '''
        if opt == '--only_snvs':
            only_snvs = True

        if opt == '--only_wt':
            only_wt = True
        
        if opt == '--mem_limit':
            mem_limit = float(arg)

        if opt == '--model_indel_structures':
            model_indel_structures = True

        if opt == '--ignore_local_pdb':
            ignore_local_pdb = True

        if opt == '--ignore_local_rindb':
            ignore_local_rindb = True

        if opt == '--ignore_local_mapping_db':
            ignore_local_mapping_db = True

        if opt == '--skip_main_output_generation':
            skip_main_output_generation = True

        if opt == '--ray_object_store_fraction':
            try:
                ray_object_store_fraction = float(arg)
            except ValueError:
                print(f'--ray_object_store_fraction needs a number, got {arg!r}')
                sys.exit(2)

        if opt == '--fetch_alignments':
            fetch_alignments = True

        if opt == '--ray_local_mode':
            ray_local_mode = True

        if opt == '--condition_1':
            condition_1_tag = arg

        if opt == '--condition_2':
            condition_2_tag = arg

        if opt == '--target':
            target = arg

        if opt == '--update_source':
            update_source = arg

        if opt == '--local_db':
            local_db = arg

        if opt == '--read_only':
            read_only = True

        if opt == '--read_hybrid':
            read_hybrid = True

        if opt == '--fast_pdb_annotation':
            fast_pdb_annotation = True

        if opt == '--target_db':
            target_db = arg

        if opt == '--get_msas':
            provide_msas = True

        if opt == '--isolate_ppi':
            isolate_ppi = True

        if opt == '--apply':
            repair_apply = True

        if opt == '--from_protein_id':
            try:
                from_protein_id = int(arg)
            except ValueError:
                print(f'--from_protein_id needs a Protein_Id, got {arg!r}')
                sys.exit(2)

        if opt == '--local_features':
            try:
                local_features = int(arg)
            except ValueError:
                local_features = 0
            if local_features < 1:
                print(f'--local_features needs a number of interacting positions >= 1, got {arg!r}')
                sys.exit(2)

        if opt == '--mode':
            search_mode = arg.strip().lower()
            if search_mode not in SEARCH_MODES:
                print(f'--mode needs one of {", ".join(SEARCH_MODES)}, got {arg!r}')
                sys.exit(2)

        if opt == '--session_id':
            try:
                repair_session_id = int(arg)
            except ValueError:
                print(f'--session_id needs a Session_Id, got {arg!r}')
                sys.exit(2)

    # Taken before infile is resolved, which turns an empty one into the working directory.
    infile_given = infile != ''

    if not output_util and not util_mode:
        if infile == '' and len(single_line_inputs) == 0:
            input_folder = '/structman/input_data/'
            if not os.path.isdir(input_folder):
                print('Did not find the input path\n\n', disclaimer)
                sys.exit(2)
            filelist = os.listdir(input_folder)

            infiles = []
            for infile in filelist:
                if infile.split('.')[-1] == 'smlf' or infile.split('.')[-1] == 'vcf':
                    infiles.append(os.path.join(input_folder, infile))
            if infiles == []:
                print('Did not find any file inside the input folder\n\n', disclaimer)
                sys.exit(2)

        elif infile == '' and len(single_line_inputs) != 0:
            infiles = [single_line_inputs]
        else:
            # make infile to global path
            infile = resolve_path(infile)
            infiles = [infile]

    if not util_mode and outfolder == '':
        outfolder = '/structman/results/'
        if not os.path.isdir(outfolder):
            if infile != '':
                outfolder = resolve_path(os.path.join(os.path.dirname(infile), 'Output'))
                if not os.path.exists(outfolder):
                    os.makedirs(outfolder)
            elif len(single_line_inputs) != 0:
                outfolder = os.getcwd()
            else:
                outfolder = None

    if config_path == '':
        # search highest to lowest priority
        search_paths = [
            os.path.dirname(infile),  # same directory as input file
            os.getcwd(),  # directory where structman command was triggered
            os.path.dirname(os.path.dirname(main_file_path)),  # top level of structman repo
            os.path.dirname(main_file_path),  # inside structman package (same level as structman_main.py)
            os.path.expanduser('~'),  # user's home folder
            '/structman/resources/', # container source folder
        ]
        search_names = ['config.txt', 'structman_config.txt']  # possible config filenames
        # search all possible paths with all possible filenames
        search_files = [os.path.join(path, name) for path in search_paths for name in search_names]
        for cfg_file in search_files:
            if os.path.exists(cfg_file):
                config_path = resolve_path(cfg_file)
                break

        if not config_path:
            print("No config file found, please use -c [Path to config]")
            sys.exit(2)


    config = Config(config_path, num_of_cores=num_of_cores, dbname = dbname, force_db_name = force_db_name,
                    output_path=outfolder, util_mode=util_mode, configure_mode=configure_mode, local_db = local_db, db_mode = db_mode,
                    basic_util_mode=basic_util_mode, output_util=output_util, external_call=False, verbosity=verbosity,
                    print_all_errors=print_all_errors, print_all_warns=print_all_warns, restartlog=restartlog)

    if show_util:
        from structman.scripts import showRin
        sys.exit(showRin.main(show_args, config))

    config.only_snvs = only_snvs
    config.only_wt = only_wt
    config.ray_local_mode = ray_local_mode
    config.condition_1_tag = condition_1_tag
    config.condition_2_tag = condition_2_tag
    config.provide_msas = provide_msas
    config.isolate_ppi = isolate_ppi
    
    if read_only is not None:
        config.read_only_mode = read_only

    if read_hybrid is not None:
        config.read_hybrid_mode = read_hybrid

    if fast_pdb_annotation is not None:
        config.fast_pdb_annotation = fast_pdb_annotation

    if model_indel_structures is not None:
        config.model_indel_structures = model_indel_structures

    if ignore_local_pdb:
        config.pdb_path = ''

    if ignore_local_rindb:
        config.rin_db_path = ''

    config.ignore_local_mapping_db = ignore_local_mapping_db
    if ignore_local_mapping_db:
        config.mapping_db_is_set = False

    config.skip_main_output_generation = skip_main_output_generation

    # Overrides the config file for one run, typically a big input that needs more
    # store. ray_init clamps it to what /dev/shm can hold.
    if ray_object_store_fraction is not None:
        config.ray_object_store_fraction = ray_object_store_fraction

    if fetch_alignments:
        config.fetch_alignments = True

    if local_features is not None:
        config.local_features = local_features

    if search_mode is not None:
        config.set_search_mode(search_mode)

    if mem_limit is not None:
        lim = ray._private.utils.get_system_memory() * mem_limit
        limit_memory(lim)
        print(f'Limit the memory consumption to {str(100 * mem_limit)}% ({str(lim / 1024. / 1024. / 1024.)} GB of RAM)')

    if chunksize is not None:
        config.chunksize = chunksize

    if config.verbosity >= 1:
        print(f"Using following config file: {config_path}")

    if dbname is not None:
        if not force_db_name:
            if dbname[:len(config.db_user_name)] != config.db_user_name:
                dbname = f'{config.db_user_name}_{dbname}'
        config.db_name = dbname

    if len(single_line_inputs) == 0:
        infile = resolve_path(infile)

    returncode = 0
    if database_util:
        if db_mode == 'reset':
            repairDB.empty(config)
        elif db_mode == 'clear':
            repairDB.clear(config)
        elif db_mode == 'create':
            if infile is not None and os.path.isfile(infile):
                config.database_source_path = infile

            repairDB.load(config)
        elif db_mode == 'destroy':
            repairDB.destroy(config)
        elif db_mode == 'export':
            if minus_p_path is None:
                print('database export needs a target_path given with -p [path to the target folder]')
                sys.exit(1)

            repairDB.export(config, minus_p_path)
        elif db_mode == 'reduce':
            if infile is None:
                sys.exit(1)
            repairDB.reduceToStructures(config, infile)
        elif db_mode == 'remove_sessions':
            repairDB.remove_sessions(config)

        elif db_mode == 'fix':
            repairDB.fix_database(config)

        elif db_mode == 'clone':
            if target_db is None:
                print('Database clone needs "--target_db" to be specified, Abort ...')
                sys.exit(1)
            repairDB.clone_db(config, target_db)

        elif db_mode == 'clone_afdb':
            if target_db is None:
                print('Database clone_afdb needs "--target_db" to be specified, Abort ...')
                sys.exit(1)
            repairDB.clone_afdb(config, target_db)

        elif db_mode == 'clone_afdb_hetero':
            if target_db is None:
                print('Database clone_afdb_hetero needs "--target_db" to be specified, Abort ...')
                sys.exit(1)
            repairDB.clone_afdb(config, target_db, template_db=config.afdb_hetero)

        elif db_mode == 'clone_afdb_homo':
            if target_db is None:
                print('Database clone_afdb_homo needs "--target_db" to be specified, Abort ...')
                sys.exit(1)
            repairDB.clone_afdb(config, target_db, template_db=config.afdb_homo)

        elif db_mode == 'repair':
            session_id = None
            if infile_given and repair_session_id is not None:
                print('Give either -i or --session_id, not both.')
                sys.exit(2)
            if infile_given:
                if not os.path.isfile(infile):
                    print(f'Input file not found: {infile}')
                    sys.exit(1)
                session_id = database.getSessionId(infile, config)
                if session_id is None:
                    print(f'No session for {infile} in {config.db_name}: it was never run against this '
                          'database, the file changed since (sessions are found by path and checksum), or the '
                          'session tables were truncated. Pick its session with --session_id instead:')
                    repairDB.print_sessions_of_proteins(config)
                    sys.exit(1)
            repairDB.repair_crashed_chunks(config, session_id=session_id, from_protein_id=from_protein_id,
                                           apply=repair_apply, original_session=repair_session_id)

    elif output_util:
        if config.verbosity >= 1:
            print(infile)
        session_id = database.getSessionId(infile, config)
        trunk, infilename = os.path.split(infile)
        # The session folder is named after the input, the files in it after input and mode.
        session_folder_name = infilename.rsplit('.', 1)[0]
        session_name = output_name(session_folder_name, config.search_mode)
        outfolder = os.path.join(trunk, 'Output')

        if out_util_mode in UNAVAILABLE_OUT_UTIL_MODES:
            # The full annotation table (which suggest builds first) and the residue level
            # PPI network read per-residue objects of the PDB format analysis, and the mass
            # modelling works on PDB format templates; none of it is part of the mmCIF
            # pipeline. The main output writes the PPI and position-position tables.
            print(f'The output utility {out_util_mode} is not available on mmCIF data.')
        elif out_util_mode == 'LSS':
            searchLargeStructures.search(config, chunksize, infile=infile)
        elif out_util_mode == 'RAS':
            outfile = os.path.join(outfolder, f'{session_name}_all_annotated_structures.smlf')
            retrieveStructures.retrieve_annotated_structures(session_id, config, outfile)
        elif out_util_mode == 'GIS':
            out_f = f'{outfolder}/{session_folder_name}'
            genes_out_package.generate_gene_isoform_scores(session_id, config, out_f, session_name)
        elif out_util_mode == 'GIN':
            out_f = f'{outfolder}/{session_folder_name}'
            genes_out_package.generate_gene_interaction_network(session_id, config, out_f, session_name)
        elif out_util_mode == 'getsubgraph':
            if target is None:
                print('getsubgraph needs a target gene ID given with --target [gene ID]')
                sys.exit(1)
            genes_out_package.retrieve_sub_graph(infile, config, trunk, session_name, target)
        elif out_util_mode == 'isoform_relations':
            out_f = f'{outfolder}/{session_folder_name}'
            genes_out_package.generate_isoform_relations(session_id, config, out_f, session_name)
        elif out_util_mode == 'gene_report':
            if target is None:
                print('gene_report needs a target gene ID given with --target [gene ID]')
                sys.exit(1)
            if session_id is None:
                print(f'Couldnt find input file {infile} in database. Is the correct database (--dbname) provided?')
                sys.exit(1)
            out_f = f'{outfolder}/{session_folder_name}'
            genes_out_package.create_gene_report(session_id, target, config, out_f, session_name)

    elif update_util:
        if minus_p_path is not None:
            config.pdb_path = minus_p_path
            config.config_parser_obj.set('user', 'pdb_path', minus_p_path)
            f = open(config_path, 'w')
            config.config_parser_obj.write(f)
            f.close()
        elif config.container_version:
            if update_pdb:
                if not os.path.exists('/structman/resources/pdb'):
                    os.mkdir('/structman/resources/pdb')
                config.pdb_path = '/structman/resources/pdb'
                config.config_parser_obj.set('user', 'pdb_path', '/structman/resources/pdb')

            if update_alphafold_db:
                if not os.path.exists('/structman/resources/alphafold_db'):
                    os.mkdir('/structman/resources/alphafold_db')
                config.path_to_model_db = '/structman/resources/alphafold_db'
                config.config_parser_obj.set('user', 'path_to_model_db', '/structman/resources/alphafold_db')

            if update_rindb:
                if not os.path.exists('/structman/resources/rindb'):
                    os.mkdir('/structman/resources/rindb')
                config.rin_db_path = '/structman/resources/rindb'
                config.config_parser_obj.set('user', 'rin_db_path', '/structman/resources/rindb')

            if update_mapping_db:
                config.mapping_db = 'struct_man_db_mapping'
                config.config_parser_obj.set('user', 'mapping_db', 'struct_man_db_mapping')
                config.check_mapping_db()
            
            if update_complex_model_db:
                if not os.path.exists('/structman/resources/complex_model_db'):
                    os.mkdir('/structman/resources/complex_model_db')
                config.complex_model_db_path = '/structman/resources/complex_model_db'
                config.config_parser_obj.set('user', 'complex_model_db_path', '/structman/resources/complex_model_db')

            f = open(config_path, 'w')
            config.config_parser_obj.write(f)
            f.close()
        update.main(config, skipUpdatePDB=not update_pdb,
                            skip_rindb=not update_rindb,
                            rin_fromScratch=update_rindb_from_scratch,
                            update_mapping_db = update_mapping_db,
                            mapping_db_from_scratch = update_mapping_db_from_scratch,
                            update_mapping_db_keep_raw_files = update_mapping_db_keep_raw_files,
                            update_alphafold_db = update_alphafold_db,
                            update_source = update_source,
                            check_search_db = check_search_db,
                            update_complex_model_db = update_complex_model_db,
                            update_search_db = update_search_db,
                            update_model_dbs = update_model_dbs,
                            model_dbs_from_scratch = model_dbs_from_scratch,
                            update_foldseek_dbs = update_foldseek_dbs,
                            foldseek_follow = foldseek_follow,
                            fetch_data = fetch_data,
                            fetch_data_index = fetch_data_index
                    )

    elif configure_mode:
        if configure_help_mode:
            print(config_util_disclaimer)
            print(f'Current path to config: {config_path}')
            if os.path.isfile(config_path):
                with open(config_path, 'r') as f:
                    page = f.read()
                    print('\n===== Content of the config: ======\n')
                    print(page)
            print('\n===== Testing database configuration: ======\n')
            print(f'{config.db_address=} {config.db_name=}')
            if config.db_address == '-':
                if not os.path.isfile(config.local_db_path):
                    print(f'Local database {config.local_db_path} not found. Create it with "structman database create".')
                    sys.exit(1)
                db, cursor = config.getDB()
                cursor.execute("SELECT COUNT(*) FROM sqlite_master WHERE type = 'table'")
                print(f'Local database {config.local_db_path}: {cursor.fetchone()[0]} tables')
                db.close()
                sys.exit(0)
            db, cursor = config.getDB()
            if db is not None:
                max_package_size, max_connections = repairDB.get_base_info(cursor)
                db.close()
                print('DB connection was successful!')
                print(f'{max_package_size=}')
                print(f'{max_connections=}')
            sys.exit(0)
        if conf_update_pdb_path is not None:
            config.config_parser_obj.set('user', 'pdb_path', conf_update_pdb_path)

        if config_variable_name is not None:
            config.config_parser_obj.set('user', config_variable_name, config_variable_value)

        f = open(config_path, 'w')
        config.config_parser_obj.write(f)
        f.close()

        f = open(config_path, 'r')
        lines = f.readlines()
        f.close()

        newlines = []
        for line in lines:
            if line == '' or line == '\n':
                continue
            newlines.append(line)

        f = open(config_path, 'w')
        f.write(''.join(newlines))
        f.close()

    else:        
        returncode = main(infiles, outfolder, config)

    sys.exit(returncode)

if __name__ == "__main__":
    structman_cli()
