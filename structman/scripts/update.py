#!/usr/bin/python3
import os
import subprocess
import sys

# if running as script, add local structman package to path
if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(os.path.realpath(__file__))))))
import structman

from structman.scripts import createPdbBaDb, updateMappingDB, updateAlphafoldModelDB, createCustomDb, updateComplexModelDB, createPdbAssemblyDb, createAssemblyRinDb, createModelDbs, createFoldseekDbs, dataRelease
from structman.base_utils.base_utils import create_mmseqs_index


def foldseek_resources(config, explicit, pdb_rebuilt: bool, model_dbs, follow: bool) -> list[str]:
    """The foldseek DBs this update builds: the ones asked for, and (unless follow is off) those whose
    source it rebuilds - the PDB one after the PDB search DB, a model DB's after the model DB. The
    implied ones are left out with a note when there is no foldseek binary."""
    from structman.lib.foldseek import binary

    implied = set()
    if follow:
        if pdb_rebuilt:
            implied.add('pdb')
        implied.update(model_dbs)
        implied -= set(explicit)
    if implied and binary.foldseek_binary(config) is None:
        print(f'Note: no foldseek binary (foldseek_path), so the foldseek DBs of {sorted(implied)} are not rebuilt '
              f'with their sources; the hit expansion will search the old ones.')
        implied = set()
    wanted = set(explicit) | implied
    return [resource for resource in createFoldseekDbs.RESOURCES if resource in wanted]


def main(
            config, skipUpdatePDB=False, skip_rindb=False, rin_fromScratch=False, update_mapping_db = False,
            mapping_db_from_scratch = False, update_mapping_db_keep_raw_files = False, update_alphafold_db = False,
            update_source = None, check_search_db = False, update_complex_model_db = False,
            update_search_db = False, update_model_dbs = (), model_dbs_from_scratch = False,
            update_foldseek_dbs = (), foldseek_follow = True, fetch_data = (), fetch_data_index = False
        ):
    skipStructureDBs = False

    verbose = True

    # 'pdb' rebuilds the PDB search database after the sync; 'search_db' rebuilds only that.
    build_pdb_search_db = (not skipUpdatePDB) or update_search_db
    custom_db = (config.custom_db_path is not None) and (config.custom_db_path != '')

    pdb_path = config.pdb_path
    pdb_update_script = config.pdb_sync_script

    foldseek_asked = bool(update_foldseek_dbs)
    update_foldseek_dbs = foldseek_resources(config, update_foldseek_dbs, build_pdb_search_db and not custom_db,
                                             update_model_dbs, foldseek_follow)
    print(f'================================\nStructMAn Update Script ({config.proc_n=}):\n Update PDB: {not skipUpdatePDB}\n Build PDB Search DB: {build_pdb_search_db}\n Update RIN DB: {not skip_rindb}\n Update AF DB: {update_alphafold_db}\n Update Mapping DB: {update_mapping_db}\n Check Search DB: {check_search_db}\n Update Complex Model DB: {update_complex_model_db}\n Model DBs (mmCIF + RINs): {list(update_model_dbs) or None}\n foldseek DBs: {list(update_foldseek_dbs) or None}\n Data release: {list(fetch_data) or None}{" (with index)" if fetch_data and fetch_data_index else ""}\n================================')

    rinerator_base_path = config.rinerator_base_path
    rin_db_path = config.rin_db_path

    mmseqs2_db_path = config.mmseqs2_db_path
    search_db_base_path = mmseqs2_db_path.rsplit('/', 1)[0]
    mmseqs2_tmp = config.mmseqs_tmp_folder
    recently_modified_structures = set()

    # Before the sync, so that a configuration problem shows now and not hours later.
    try:
        if build_pdb_search_db and not custom_db:
            createPdbAssemblyDb.preflight(config, need_mirror = skipUpdatePDB)
        if not skip_rindb:
            createAssemblyRinDb.preflight(config, need_mirror = skipUpdatePDB)
        if update_model_dbs:
            createModelDbs.preflight(config, list(update_model_dbs))
        if update_foldseek_dbs:
            # Its inputs may only be built by this same run (search DB, model DBs): checked later.
            try:
                createFoldseekDbs.preflight(config, [])
            except createFoldseekDbs.FoldseekDbBuildError as e:
                if foldseek_asked:
                    raise
                # Only rebuilt along with their sources: no reason to hold those back.
                print(f'Note: the foldseek DBs {update_foldseek_dbs} are not rebuilt: {e}')
                update_foldseek_dbs = []
        elif foldseek_follow:
            stale = createFoldseekDbs.stale_dbs(config)
            if stale:
                print(f'Note: the foldseek DBs of {sorted(stale)} are older than their MMseqs2 search DBs; '
                      f'rebuild them with: structman update {" ".join("foldseek_" + r for r in sorted(stale))}')
    except (createPdbAssemblyDb.SearchDbBuildError, createAssemblyRinDb.RinDbBuildError, createModelDbs.ModelDbBuildError,
            createFoldseekDbs.FoldseekDbBuildError) as e:
        print(f'\n!!! ERROR !!!\n{e}\n')
        sys.exit(1)

    if not skipStructureDBs:
        if not skipUpdatePDB:
            if not os.path.exists(pdb_path):
                print('ERROR: Did not found local pdb')
                return
            # Set the BASE_DIR variable in the sync script
            f = open(pdb_update_script, 'r')
            lines = f.readlines()
            f.close()
            newlines = []
            for line in lines:
                if line.count('BASE_DIR=') == 1:
                    line = 'BASE_DIR="%s"\n' % pdb_path
                newlines.append(line)
            f = open(pdb_update_script, 'w')
            f.write(''.join(newlines))
            f.close()

            # update local pdb
            if verbose:
                p = subprocess.Popen([pdb_update_script])
            else:
                FNULL = open(os.devnull, 'w')
                p = subprocess.Popen([pdb_update_script], stderr=FNULL, stdout=FNULL)
            p.wait()
            sync_returncode = p.returncode

            p = subprocess.Popen(['chmod', '777', '-R', '.'], cwd=pdb_path)
            p.wait()

            # The sync script exits non-zero only after it has already retried the
            # failing directories, so reaching here means the mirror could not be
            # completed. Everything below is built by walking that mirror, so
            # carrying on would spend hours producing a search database and a RIN
            # database that are silently short by exactly the entries that failed
            # to download - and the next run would have to redo all of it anyway.
            # Stop instead, with a non-zero exit code so a scripted update fails
            # loudly rather than looking like it worked.
            if sync_returncode != 0:
                print(
                    f'\n!!! ERROR !!!\nThe PDB sync script exited with '
                    f'{sync_returncode}: the local PDB mirror at {pdb_path} is '
                    f'INCOMPLETE (see the directory list above).\nStopping the '
                    f'update: anything built from a partial mirror - the MMseqs2 '
                    f'search database, the RIN database - would be missing the '
                    f'same entries.\nRe-run the update to resume the download; '
                    f'rsync continues where it stopped.\n'
                )
                sys.exit(1)

            print('Update PDB done')

        if update_alphafold_db:
            updateAlphafoldModelDB.main(config)

        if update_complex_model_db:
            updateComplexModelDB.main(config)

        if not skip_rindb:
            # RINs of the mmCIF assemblies, computed by structman.lib.rin_engine into
            # RINdb_assemblies next to rin_db_path. RINerator (structman.lib.createRINdb) is no
            # longer run here; its DB stays as it is for the runtime until that is switched over,
            # and the RINs of models are still computed on the fly by the runtime.
            try:
                createAssemblyRinDb.build_rin_db(config, from_scratch = rin_fromScratch)
            except createAssemblyRinDb.RinDbBuildError as e:
                print(f'\n!!! ERROR !!!\n{e}\n')
                sys.exit(1)

            print('Update RIN db done')

    if build_pdb_search_db:
        if custom_db:
            # MMseqs2.search builds and indexes the custom database itself.
            createCustomDb.main(config)
        else:
            # From the mmCIF assemblies, written as pdb_assemblies_mmseqs2_search_db next to
            # mmseqs2_db_path (see createPdbAssemblyDb).
            try:
                createPdbAssemblyDb.build_search_db(config, update_source = update_source)
            except createPdbAssemblyDb.SearchDbBuildError as e:
                print(f'\n!!! ERROR !!!\n{e}\nThe PDB search database was not rebuilt.\n')
                sys.exit(1)

            # A full PDB update refreshes the AlphaFold model database too, as it always did;
            # 'search_db' is about the PDB database alone. update_model_db starts ray, which stops
            # any ray cluster on the node - so only when there is a model database at all.
            if not skipUpdatePDB and config.path_to_model_db:
                model_db_fasta_name = 'model_db_mmseqs2'
                config.model_db_fasta_path = f'{search_db_base_path}/{model_db_fasta_name}'
                createPdbBaDb.update_model_db(config, update_source = update_source, init_ray = True)

                if config.model_db_fasta_created:

                    create_mmseqs_index(model_db_fasta_name, search_db_base_path, mmseqs2_tmp)

                    print("Model search database for MMseqs2 created!")

    if update_alphafold_db:
        model_db_fasta_name = 'model_db_mmseqs2'
        config.model_db_fasta_path = f'{search_db_base_path}/{model_db_fasta_name}'
        createPdbBaDb.update_model_db(config, update_source = update_source, init_ray = True)
        if config.model_db_fasta_created:

            create_mmseqs_index(model_db_fasta_name, search_db_base_path, mmseqs2_tmp)

            print("Model search database for MMseqs2 created!")
    
    if update_complex_model_db:
        complex_model_db_fasta_name = 'complex_model_db_mmseqs2'
        config.complex_model_db_fasta_path = f'{search_db_base_path}/{complex_model_db_fasta_name}'
        createPdbBaDb.create_complex_model_db_fasta(config, update_source = update_source)
        
        if config.complex_model_db_fasta_created:

            create_mmseqs_index(complex_model_db_fasta_name, search_db_base_path, mmseqs2_tmp)

            print("Complex Model search database for MMseqs2 created!")

    if update_model_dbs:
        # mmCIF versions of the model resources with rin_engine RINs (see createModelDbs).
        try:
            createModelDbs.build(config, list(update_model_dbs), from_scratch = model_dbs_from_scratch)
        except createModelDbs.ModelDbBuildError as e:
            print(f'\n!!! ERROR !!!\n{e}\n')
            sys.exit(1)

    if update_foldseek_dbs:
        # After the search DB and the model DBs, which are its inputs.
        try:
            createFoldseekDbs.preflight(config, list(update_foldseek_dbs))
            createFoldseekDbs.build(config, list(update_foldseek_dbs))
        except createFoldseekDbs.FoldseekDbBuildError as e:
            print(f'\n!!! ERROR !!!\n{e}\n')
            if foldseek_asked:
                sys.exit(1)
            # Only rebuilt along with their sources, which are done: the rest of the update goes on.
            print(f'The foldseek DBs {update_foldseek_dbs} were not rebuilt; the hit expansion searches the old ones.\n')

    if check_search_db and 'pdb' not in fetch_data:
        _, _, assembly_db_path = createPdbAssemblyDb.search_db_paths(mmseqs2_db_path)
        if os.path.isfile(assembly_db_path):
            print(f'The PDB assembly search database is in place: {assembly_db_path}')
        else:
            fetch_data = ['pdb'] + list(fetch_data)

    if fetch_data:
        try:
            dataRelease.install(config, list(fetch_data), index = fetch_data_index)
        except dataRelease.DataReleaseError as e:
            print(f'\n!!! ERROR !!!\n{e}\nWithout a local PDB mirror there is no other source; with one: structman update search_db\n')
            sys.exit(1)

    # update the mapping database
    if update_mapping_db:
        updateMappingDB.main(config, fromScratch = mapping_db_from_scratch, update_mapping_db_keep_raw_files = update_mapping_db_keep_raw_files)

    # update the human proteome mmseqs db, TODO if we want a simple mutation-calling for fasta inputs.

    print('Hurray!')


if __name__ == "__main__":
    config_path = sys.argv[1]
    if not os.path.isfile(config_path):
        print('ERROR: Need path to config file as second argument.')
        sys.exit(1)
    config = structman.Config(config_path, external_call=True)
    main(config)
