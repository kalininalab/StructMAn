"""AlphaFold DB monomers from the EBI, for installs without the AlphaFold model databases.

When no afdb SQL database is configured (afdb_mmcif / afdb in the config) and config.afdb_online is
on, an AlphaFold structure id `AF-<accession>-F1` is read from the AlphaFold DB API:

    https://alphafold.ebi.ac.uk/api/prediction/<accession>  -> the entry whose entryId is the id,
                                                                with its sequence and cifUrl

and the model is downloaded into the structure cache (structure_cache.py). Only F1 exists online;
the fragments of proteins over 2700 residues are bulk downloads only, so those proteins get no
AlphaFold model in this mode. The EBI mmCIF files carry _entity_poly, _pdbx_poly_seq_scheme and the
pLDDT in B_iso, like the models of `structman update model_dbs`, so they take the same path through
the parser and the RIN engine.

Which models a run uses comes from the search: own_model_fasta writes the input proteins' own models
as a FASTA that MMseqs2.search searches like any other DB (ids AF-<accession>-F1:A), and a downloaded
AlphaFold search DB (afdb_mmcif_mmseqs2_search_db, `structman update fetch_data`) adds the
homologous models, fetched here on demand.

Worker processes import this module; it keeps structman.base_utils.base_utils out of its imports.
"""

from __future__ import annotations

import gzip
import json
import os
import re
import urllib.error
from concurrent.futures import ThreadPoolExecutor

from structman.lib import structure_cache

API_URL = 'https://alphafold.ebi.ac.uk/api/prediction/{accession}'
# Parallel API requests while the own models of a run are looked up.
API_THREADS = 8

_MODEL_ID_RE = re.compile(r'^AF-(?P<accession>.+)-F(?P<fragment>[0-9]+)$')
# UniProt accessions, with an optional isoform number.
_ACCESSION_RE = re.compile(r'^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$')


def sql_configured(config) -> bool:
    """Whether an afdb SQL database is configured (the rule of afdb_retrieval.model_database_name)."""
    return bool(getattr(config, 'afdb_mmcif', None) or getattr(config, 'afdb', None))


def enabled(config) -> bool:
    """Whether AlphaFold monomers come from the EBI in this run."""
    return bool(getattr(config, 'afdb_online', True)) and not sql_configured(config)


def split_model_id(structure_id: str) -> tuple[str, int] | None:
    """AF-P12345-F1 -> ('P12345', 1); None for other ids."""
    match = _MODEL_ID_RE.match(structure_id)
    if match is None:
        return None
    return match.group('accession'), int(match.group('fragment'))


def model_id(accession: str) -> str:
    return f'AF-{accession}-F1'


def is_accession(text: str) -> bool:
    return _ACCESSION_RE.match(text) is not None


def _warn(config, text: str) -> None:
    errorlog = getattr(config, 'errorlog', None)
    if errorlog is not None:
        errorlog.add_warning(text)


def prediction(accession: str, config) -> dict | None:
    """The AlphaFold DB API entry of AF-<accession>-F1 ({} when there is none), None when the API
    could not be reached. Answers are cached, the empty ones too."""
    folder = structure_cache.afdb_folder(config, accession)
    path = None if folder is None else os.path.join(folder, f'{accession}.json')
    if path is not None and os.path.isfile(path):
        try:
            with open(path) as f:
                return json.load(f)
        except (OSError, ValueError):
            pass

    try:
        body = structure_cache.download(API_URL.format(accession = accession))
    except (urllib.error.URLError, OSError) as err:
        _warn(config, f'AlphaFold DB API not reachable for {accession}: {err}')
        return None
    entry: dict = {}
    if body is not None:
        try:
            entries = json.loads(body)
        except ValueError as err:
            _warn(config, f'AlphaFold DB API answered {accession} with no JSON: {err}')
            return None
        wanted = model_id(accession)
        entry = next((e for e in entries if isinstance(e, dict) and e.get('entryId') == wanted), {})
    structure_cache.store(path, json.dumps(entry).encode(), config)
    return entry


def model_file(structure_id: str, config) -> tuple[str | None, str | None]:
    """(path in the structure cache, None) or (None, mmCIF text) of an AlphaFold model; (None, None)
    when the AlphaFold DB has no such model or cannot be reached."""
    parsed = split_model_id(structure_id)
    if parsed is None or parsed[1] != 1:
        return None, None
    accession = parsed[0]
    folder = structure_cache.afdb_folder(config, accession)
    path = None if folder is None else os.path.join(folder, f'{structure_id}.cif.gz')
    if path is not None and os.path.isfile(path):
        return path, None

    entry = prediction(accession, config)
    url = (entry or {}).get('cifUrl')
    if not url:
        return None, None
    try:
        body = structure_cache.download(url)
    except (urllib.error.URLError, OSError) as err:
        _warn(config, f'Could not download {url}: {err}')
        return None, None
    if body is None:
        return None, None
    if structure_cache.store(path, gzip.compress(body, compresslevel = 6), config):
        return path, None
    return None, body.decode('utf-8', errors = 'replace')


def own_model_sequences(accessions, config) -> dict[str, str]:
    """{AF-<accession>-F1: model sequence} of the accessions that have a model in the AlphaFold DB."""
    accessions = sorted({accession for accession in accessions if accession and is_accession(accession)})
    if not accessions:
        return {}
    with ThreadPoolExecutor(max_workers = API_THREADS) as pool:
        entries = list(pool.map(lambda accession: prediction(accession, config), accessions))
    sequences = {}
    for accession, entry in zip(accessions, entries):
        sequence = (entry or {}).get('sequence')
        if sequence:
            sequences[model_id(accession)] = sequence
    return sequences


def own_model_fasta(accessions, path: str, config) -> int:
    """Write the own AlphaFold models of the accessions as a search FASTA (ids <model id>:A, the
    chain of every AlphaFold DB monomer); returns the number of models."""
    sequences = own_model_sequences(accessions, config)
    if not sequences:
        return 0
    with open(path, 'w') as f:
        for structure_id, sequence in sequences.items():
            f.write(f'>{structure_id}:A\n{sequence}\n')
    return len(sequences)
