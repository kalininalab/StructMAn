"""The on-disk cache of structures fetched from the internet, and of the RINs computed from them.

Without a local PDB mirror and without the AlphaFold model databases, structures are downloaded:
PDB assemblies and the headers of their entries from the RCSB (assembly_retrieval,
structure_source.entry_header), AlphaFold monomers from the AlphaFold DB at the EBI (afdb_online).
A structure is used several times per run (complex parsing, alignment, structural analysis) and
again by later runs, so every download is kept, under config.structure_cache_path:

    pdb/data/assemblies/mmCIF/divided/<xx>/<id>-assembly<n>.cif.gz    the mirror's own layout
    pdb_headers/<xx>/<id>.header.cif.gz       the entry file up to _atom_site
    afdb/<acc[-2:]>/<model id>.cif.gz         AlphaFold models
    afdb/<acc[-2:]>/<accession>.json          AlphaFold DB API answer ([] = no model)
    rins/<xx>/<structure id>.rin.zst          RINs computed from cached structures

Files are written to a temporary name and renamed, so ray workers that fetch the same structure at
the same time never see half a file. The cache is never cleaned up by StructMAn; deleting the folder
is always safe.

Worker processes import this module; it keeps structman.base_utils.base_utils out of its imports.
"""

from __future__ import annotations

import os
import urllib.error
import urllib.request

from structman import _version
from structman.lib import mmcifParser

DOWNLOAD_TIMEOUT = 60
# The AlphaFold DB answers requests without a User-Agent with 403.
USER_AGENT = f'StructMAn/{_version.__version__} (https://github.com/kalininalab/StructMAn)'


def cache_folder(config) -> str | None:
    folder = getattr(config, 'structure_cache_path', None)
    return folder or None


def assembly_path(config, pdb_id: str, assembly_nr: int) -> str | None:
    folder = cache_folder(config)
    if folder is None:
        return None
    return mmcifParser.assembly_file_path(os.path.join(folder, 'pdb'), pdb_id, assembly_nr)


def header_path(config, pdb_id: str) -> str | None:
    folder = cache_folder(config)
    if folder is None:
        return None
    lower_id = pdb_id.lower()
    return os.path.join(folder, 'pdb_headers', lower_id[-3:-1], f'{lower_id}.header.cif.gz')


def afdb_folder(config, accession: str) -> str | None:
    folder = cache_folder(config)
    if folder is None:
        return None
    return os.path.join(folder, 'afdb', accession[-2:])


def rin_path(config, structure_id: str) -> str | None:
    folder = cache_folder(config)
    if folder is None:
        return None
    from structman.lib.rin_engine import storage
    return storage.rin_file_path(os.path.join(folder, 'rins'), structure_id)


def write_atomic(path: str, data: bytes) -> None:
    """Write data to path through a temporary file in the same folder."""
    os.makedirs(os.path.dirname(path), exist_ok = True)
    tmp_path = f'{path}.tmp.{os.getpid()}'
    try:
        with open(tmp_path, 'wb') as f:
            f.write(data)
        os.replace(tmp_path, path)
    except BaseException:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def store(path: str | None, data: bytes, config) -> bool:
    """write_atomic, but a cache that cannot be written only costs a warning."""
    if path is None:
        return False
    try:
        write_atomic(path, data)
        return True
    except OSError as err:
        errorlog = getattr(config, 'errorlog', None)
        if errorlog is not None:
            errorlog.add_warning(f'Could not write {path} to the structure cache: {err}')
        return False


def download(url: str, timeout: int = DOWNLOAD_TIMEOUT) -> bytes | None:
    """The body of url; None for 404 and 400 (no such entry). Other failures raise
    urllib.error.URLError or OSError."""
    request = urllib.request.Request(url, headers = {'User-Agent': USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout = timeout) as response:
            return response.read()
    except urllib.error.HTTPError as err:
        if err.code in (400, 404):
            return None
        raise
