"""The StructMAn data release: the search data an install without local databases downloads.

A local install has no PDB mirror and no AlphaFold model databases, so it cannot build the search
DBs itself. They are exported on the server and published on Zenodo as one dataset record, a new
version per release:

    pdb                 pdb_assemblies.fasta.gz              the MMseqs2 search FASTA of the PDB
                                                             assemblies (createPdbAssemblyDb)
    pdb_foldseek        pdb_assemblies_foldseek_db.tar.zst   the foldseek DB of the same assemblies,
                                                             without index (createFoldseekDbs)
    afdb                afdb_ebi.fasta.gz                    the MMseqs2 search FASTA of the
                                                             AlphaFold DB monomers the EBI serves
                                                             one by one (UniProt models only)
    manifest.json       format, dates, sha256 and size of every file

`install` (structman update fetch_data [pdb_foldseek] [afdb] [index]) downloads them next to
mmseqs2_db_path, under the names the runtime looks for (MMseqs2.search_databases,
createFoldseekDbs.foldseek_db_paths), and builds the MMseqs2 DBs; the indexes are built on request
only (index: 1.75 GB for the PDB, 38 GB for the AlphaFold DB). The structures themselves are
downloaded at runtime (structure_cache, afdb_online).

Where the release is read from: config key data_release_url (a folder or an http(s) base URL that
holds manifest.json), else the Zenodo record of resources/data_release.json.

Maintainer side, on the server:

    python -m structman.scripts.dataRelease export --blast_db <folder of the search DBs> --out <dir>
    python -m structman.scripts.dataRelease upload --release <dir> --creator 'Family, Given' [--new_version_of <record>]

upload leaves a draft on Zenodo; it is published in the Zenodo web interface (or with --publish).
The token is read from ZENODO_TOKEN or ~/.zenodo_token (~/.zenodo_sandbox_token with --sandbox).
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.request
from dataclasses import dataclass

if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(os.path.realpath(__file__))))))

from structman import _version

RELEASE_FORMAT = 1
MANIFEST_NAME = 'manifest.json'
# Written next to the installed DBs: which release they came from.
INSTALLED_NAME = 'data_release_installed.json'
DOWNLOAD_TIMEOUT = 120
CHUNK = 1 << 22


@dataclass(frozen = True)
class Part:
    name: str
    file: str
    # The search FASTA (MMseqs2 parts) or the foldseek DB folder (foldseek parts), in the blast_db folder.
    target: str
    description: str


PARTS = {
    'pdb': Part('pdb', 'pdb_assemblies.fasta.gz', 'pdb_assemblies_mmseqs2',
                'MMseqs2 search FASTA of the PDB biological assemblies'),
    'pdb_foldseek': Part('pdb_foldseek', 'pdb_assemblies_foldseek_db.tar.zst', 'pdb_assemblies',
                         'foldseek DB of the PDB biological assemblies, without index'),
    'afdb': Part('afdb', 'afdb_ebi.fasta.gz', 'afdb_mmcif_mmseqs2',
                 'MMseqs2 search FASTA of the AlphaFold DB monomers served by the EBI'),
}


class DataReleaseError(Exception):
    pass


def _log(text: str) -> None:
    print(text, flush = True)


def sha256_of(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, 'rb') as f:
        while block := f.read(CHUNK):
            digest.update(block)
    return digest.hexdigest()


# ---------------------------------------------------------------------------------------------
# Export (server side)

def _gzip_stream(lines, target: str) -> None:
    """Write the text lines to target gzip compressed, through pigz when there is one."""
    tmp_path = f'{target}.tmp.{os.getpid()}'
    pigz = shutil.which('pigz')
    try:
        if pigz:
            with open(tmp_path, 'wb') as out:
                process = subprocess.Popen([pigz, '-6', '-c'], stdin = subprocess.PIPE, stdout = out)
                for line in lines:
                    process.stdin.write(line)
                process.stdin.close()
                if process.wait() != 0:
                    raise DataReleaseError(f'pigz failed writing {target}')
        else:
            with gzip.open(tmp_path, 'wb', compresslevel = 6) as out:
                for line in lines:
                    out.write(line)
        os.replace(tmp_path, target)
    except BaseException:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def _read_lines(path: str):
    with open(path, 'rb') as f:
        yield from f


def ebi_records(lines):
    """The FASTA lines with every header reduced to its AlphaFold DB ids of UniProt accessions;
    records with none left are dropped (the numeric ids of the collaboration models)."""
    from structman.lib import afdb_online

    keep = False
    for line in lines:
        if line.startswith(b'>'):
            ids = [entry for entry in line[1:].decode().strip().split(',')
                   if (parsed := afdb_online.split_model_id(entry.split(':')[0])) is not None
                   and parsed[1] == 1 and afdb_online.is_accession(parsed[0])]
            keep = bool(ids)
            if keep:
                yield f'>{",".join(ids)}\n'.encode()
        elif keep:
            yield line


def _foldseek_files(folder: str) -> list[str]:
    """The files of a foldseek DB folder that a search needs: no index, no lock or tmp files."""
    names = []
    for name in sorted(os.listdir(folder)):
        if '.idx' in name or name.endswith(('.lock', '.tmp')) or '_ss_h' in name:
            continue
        names.append(name)
    return names


def _tar_zst(folder: str, names: list[str], target: str, level: int = 10) -> None:
    import zstandard

    tmp_path = f'{target}.tmp.{os.getpid()}'
    try:
        compressor = zstandard.ZstdCompressor(level = level, threads = -1)
        with open(tmp_path, 'wb') as raw, compressor.stream_writer(raw) as writer:
            with tarfile.open(fileobj = writer, mode = 'w|') as tar:
                for name in names:
                    tar.add(os.path.join(folder, name), arcname = name, recursive = False)
        os.replace(tmp_path, target)
    except BaseException:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def export(blast_db: str, out: str, parts: list[str]) -> dict:
    """Write the release files of the parts and manifest.json to out; returns the manifest."""
    from structman.scripts import createFoldseekDbs, createModelDbs, createPdbAssemblyDb

    os.makedirs(out, exist_ok = True)
    sources = {
        'pdb': os.path.join(blast_db, createPdbAssemblyDb.FASTA_NAME),
        'afdb': os.path.join(blast_db, f'{createModelDbs.SEARCH_DB_NAMES["afdb"]}_mmseqs2'),
        'pdb_foldseek': os.path.join(blast_db, createFoldseekDbs.FOLDER_NAME, createFoldseekDbs.DB_NAMES['pdb']),
    }
    manifest = {'format': RELEASE_FORMAT, 'created': datetime.date.today().isoformat(),
                'structman_version': _version.__version__, 'files': {}}
    for name in parts:
        part = PARTS[name]
        source = sources[name]
        if not os.path.exists(source):
            raise DataReleaseError(f'The source of {name} does not exist: {source}')
        target = os.path.join(out, part.file)
        t0 = time.time()
        if name == 'pdb':
            _gzip_stream(_read_lines(source), target)
        elif name == 'afdb':
            _gzip_stream(ebi_records(_read_lines(source)), target)
        else:
            _tar_zst(source, _foldseek_files(source), target)
        manifest['files'][part.file] = {
            'part': name, 'description': part.description, 'size': os.path.getsize(target), 'sha256': sha256_of(target),
            'source_date': datetime.date.fromtimestamp(os.path.getmtime(source)).isoformat(),
        }
        _log(f'{part.file}: {os.path.getsize(target) / 1e6:.1f} MB from {source} ({time.time() - t0:.0f} s)')
    with open(os.path.join(out, MANIFEST_NAME), 'w') as f:
        json.dump(manifest, f, indent = 2)
    return manifest


# ---------------------------------------------------------------------------------------------
# Install (user side)

def release_source(config) -> str:
    """The folder or base URL of the release (with a trailing '/' for URLs)."""
    url = getattr(config, 'data_release_url', None)
    if url:
        return url if not url.startswith(('http://', 'https://')) or url.endswith('/') else f'{url}/'
    from structman.settings import RESOURCES_DIR
    with open(os.path.join(RESOURCES_DIR, 'data_release.json')) as f:
        record = json.load(f).get('zenodo_record')
    if not record:
        raise DataReleaseError(
            'This package names no data release yet; set data_release_url in the config to a release folder or URL.')
    return f'https://zenodo.org/records/{record}/files/'


def _url(source: str, name: str) -> str:
    if source.startswith('https://zenodo.org/'):
        return f'{source}{name}?download=1'
    return f'{source}{name}'


def _request(url: str, start: int = 0):
    from structman.lib.structure_cache import USER_AGENT
    headers = {'User-Agent': USER_AGENT}
    if start:
        headers['Range'] = f'bytes={start}-'
    return urllib.request.urlopen(urllib.request.Request(url, headers = headers), timeout = DOWNLOAD_TIMEOUT)


def read_manifest(source: str, tries: int = 5) -> dict:
    if not source.startswith(('http://', 'https://')):
        with open(os.path.join(source, MANIFEST_NAME)) as f:
            return json.load(f)
    for attempt in range(1, tries + 1):
        try:
            with _request(_url(source, MANIFEST_NAME)) as response:
                return json.loads(response.read())
        except urllib.error.HTTPError as err:
            # 404: no such release; 5xx (Zenodo is down now and then) is worth waiting for.
            if err.code < 500 or attempt == tries:
                raise DataReleaseError(f'Could not read the release manifest at {source}: {err}') from err
        except (urllib.error.URLError, OSError, ValueError) as err:
            if attempt == tries:
                raise DataReleaseError(f'Could not read the release manifest at {source}: {err}') from err
        _log(f'The release manifest at {source} could not be read, attempt {attempt} of {tries}; retrying')
        time.sleep(10 * attempt)


def fetch_file(source: str, name: str, info: dict, folder: str, tries: int = 5) -> str:
    """The release file in folder, downloaded (resumed where a partial one exists) and checked."""
    target = os.path.join(folder, name)
    if not source.startswith(('http://', 'https://')):
        local = os.path.join(source, name)
        if sha256_of(local) != info['sha256']:
            raise DataReleaseError(f'{local} does not match its sha256 in the manifest')
        return local
    if os.path.isfile(target) and os.path.getsize(target) == info['size'] and sha256_of(target) == info['sha256']:
        return target
    partial = f'{target}.part'
    for attempt in range(1, tries + 1):
        start = os.path.getsize(partial) if os.path.isfile(partial) else 0
        if start > info['size']:
            os.remove(partial)
            start = 0
        try:
            with _request(_url(source, name), start) as response:
                if start and response.status != 206:
                    start = 0
                with open(partial, 'ab' if start else 'wb') as f:
                    shutil.copyfileobj(response, f, length = CHUNK)
            break
        except (urllib.error.URLError, OSError) as err:
            _log(f'Download of {name} interrupted ({err}), attempt {attempt} of {tries}')
            if attempt == tries:
                raise DataReleaseError(f'Could not download {name} from {source}: {err}') from err
            time.sleep(5 * attempt)
    if sha256_of(partial) != info['sha256']:
        os.remove(partial)
        raise DataReleaseError(f'{name} does not match its sha256 in the manifest; the download was removed, try again')
    os.replace(partial, target)
    return target


def _gunzip(source: str, target: str) -> None:
    tmp_path = f'{target}.tmp.{os.getpid()}'
    with gzip.open(source, 'rb') as f, open(tmp_path, 'wb') as out:
        shutil.copyfileobj(f, out, length = CHUNK)
    os.replace(tmp_path, target)


def _untar_zst(source: str, target_folder: str) -> None:
    import zstandard

    building = f'{target_folder}.building'
    shutil.rmtree(building, ignore_errors = True)
    os.makedirs(building)
    with open(source, 'rb') as raw, zstandard.ZstdDecompressor().stream_reader(raw) as reader:
        with tarfile.open(fileobj = reader, mode = 'r|') as tar:
            tar.extractall(building, filter = 'data')
    if os.path.isdir(target_folder):
        shutil.rmtree(target_folder)
    os.replace(building, target_folder)


def install(config, parts: list[str], index: bool = False) -> dict:
    """Download the parts of the data release and build their DBs next to config.mmseqs2_db_path;
    returns {part: installed DB path}."""
    from structman.base_utils.base_utils import create_mmseqs_index
    from structman.scripts import createFoldseekDbs, createPdbAssemblyDb

    folder, _, _ = createPdbAssemblyDb.search_db_paths(config.mmseqs2_db_path)
    os.makedirs(folder, exist_ok = True)
    downloads = os.path.join(folder, 'downloads')
    os.makedirs(downloads, exist_ok = True)

    from filelock import FileLock
    source = release_source(config)
    with FileLock(os.path.join(folder, 'data_release.lock')):
        manifest = read_manifest(source)
        if manifest.get('format') != RELEASE_FORMAT:
            raise DataReleaseError(f'The release at {source} has format {manifest.get("format")}, this StructMAn reads {RELEASE_FORMAT}')
        files = {info['part']: (name, info) for name, info in manifest['files'].items()}
        installed = {}
        for part_name in parts:
            if part_name not in files:
                raise DataReleaseError(f'The release at {source} has no {part_name} part')
            part = PARTS[part_name]
            name, info = files[part_name]
            _log(f'{name}: {info["size"] / 1e6:.0f} MB, release of {manifest.get("created")}')
            path = fetch_file(source, name, info, downloads)
            if part_name == 'pdb_foldseek':
                target = os.path.join(createFoldseekDbs.foldseek_db_folder(config.mmseqs2_db_path), part.target)
                _untar_zst(path, target)
                installed[part_name] = createFoldseekDbs.foldseek_db_path(config.mmseqs2_db_path, 'pdb')
            else:
                _gunzip(path, os.path.join(folder, part.target))
                installed[part_name] = create_mmseqs_index(part.target, folder, config.mmseqs_tmp_folder, dbtype = 1,
                                                           mmseqs_bin = getattr(config, 'mmseqs2_path', None) or 'mmseqs',
                                                           index = index)
                os.remove(os.path.join(folder, part.target))
            if os.path.dirname(path) == downloads:
                os.remove(path)
            _log(f'Installed {part_name}: {installed[part_name]}')

        record_path = os.path.join(folder, INSTALLED_NAME)
        record = {}
        if os.path.isfile(record_path):
            with open(record_path) as f:
                record = json.load(f)
        for part_name in parts:
            name, info = files[part_name]
            record[part_name] = {'file': name, 'sha256': info['sha256'], 'release': manifest.get('created'), 'source': source}
        with open(record_path, 'w') as f:
            json.dump(record, f, indent = 2)
    shutil.rmtree(downloads, ignore_errors = True)
    return installed


# ---------------------------------------------------------------------------------------------
# Upload to Zenodo (maintainer side)

def _zenodo_token(sandbox: bool) -> str:
    token = os.environ.get('ZENODO_SANDBOX_TOKEN' if sandbox else 'ZENODO_TOKEN')
    if token:
        return token.strip()
    path = os.path.expanduser('~/.zenodo_sandbox_token' if sandbox else '~/.zenodo_token')
    if not os.path.isfile(path):
        raise DataReleaseError(f'No Zenodo token: set ZENODO_TOKEN or write it to {path}')
    with open(path) as f:
        return f.read().strip()


def _zenodo(method: str, url: str, token: str, data = None, content_type: str = 'application/json'):
    headers = {'Authorization': f'Bearer {token}', 'Content-Type': content_type}
    if isinstance(data, _ProgressReader):
        # urllib would send a file object chunked, without a length.
        headers['Content-Length'] = str(data.size)
    request = urllib.request.Request(url, data = data, method = method, headers = headers)
    try:
        with urllib.request.urlopen(request, timeout = 600) as response:
            body = response.read()
    except urllib.error.HTTPError as err:
        raise DataReleaseError(f'Zenodo {method} {url}: HTTP {err.code} {err.read().decode(errors = "replace")[:500]}') from err
    return json.loads(body) if body else {}


class _ProgressReader:
    """A file object for urllib uploads that reports every 10%."""

    def __init__(self, path: str):
        self.f = open(path, 'rb')
        self.size = os.path.getsize(path)
        self.done = 0
        self.next_report = 0.1

    def read(self, n = -1):
        block = self.f.read(CHUNK if n is None or n < 0 else n)
        self.done += len(block)
        if self.size and self.done / self.size >= self.next_report:
            _log(f'  {self.done / self.size:.0%}')
            self.next_report += 0.1
        return block

    def __len__(self):
        return self.size


def upload(release: str, creators: list[str], new_version_of: str | None, sandbox: bool, publish: bool) -> str:
    """Upload a release folder to a Zenodo draft (or a new version of a record); returns its URL."""
    host = 'https://sandbox.zenodo.org' if sandbox else 'https://zenodo.org'
    token = _zenodo_token(sandbox)
    with open(os.path.join(release, MANIFEST_NAME)) as f:
        manifest = json.load(f)

    if new_version_of:
        draft = _zenodo('POST', f'{host}/api/deposit/depositions/{new_version_of}/actions/newversion', token)
        deposition = _zenodo('GET', draft['links']['latest_draft'], token)
        for old_file in deposition.get('files', []):
            _zenodo('DELETE', old_file['links']['self'], token)
    else:
        deposition = _zenodo('POST', f'{host}/api/deposit/depositions', token, data = b'{}')
    bucket = deposition['links']['bucket']

    names = list(manifest['files']) + [MANIFEST_NAME]
    for name in names:
        path = os.path.join(release, name)
        _log(f'Uploading {name} ({os.path.getsize(path) / 1e6:.0f} MB)')
        reader = _ProgressReader(path)
        try:
            _zenodo('PUT', f'{bucket}/{name}', token, data = reader, content_type = 'application/octet-stream')
        finally:
            reader.f.close()

    parts = '\n'.join(f'<li>{name}: {info["description"]} (source of {info["source_date"]})</li>' for name, info in manifest['files'].items())
    metadata = {'metadata': {
        'title': f'StructMAn search data {manifest["created"]}',
        'upload_type': 'dataset',
        'description': ('<p>Search databases for local installations of StructMAn, which have no local PDB mirror '
                        'and no AlphaFold model databases. Downloaded by <code>structman update fetch_data</code>; '
                        f'manifest.json lists the files with their sha256.</p><ul>{parts}</ul>'
                        '<p>Derived from the biological assemblies of the RCSB Protein Data Bank (CC0) and from the '
                        'AlphaFold Protein Structure Database (CC-BY 4.0; Jumper et al. 2021, Nature 596:583; '
                        'Varadi et al. 2024, Nucleic Acids Res. 52:D368).</p>'),
        'creators': [{'name': creator} for creator in creators],
        'license': 'cc-by-4.0',
        'version': manifest['created'],
    }}
    _zenodo('PUT', deposition['links']['self'], token, data = json.dumps(metadata).encode())
    if publish:
        published = _zenodo('POST', deposition['links']['publish'], token)
        _log(f'Published: {published["links"]["html"]} (record {published["record_id"]})')
        return published['links']['html']
    _log(f'Draft ready, check and publish it at: {deposition["links"]["html"]} (deposition {deposition["id"]})')
    return deposition['links']['html']


def cli(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description = 'Export, upload or install the StructMAn data release.')
    sub = parser.add_subparsers(dest = 'command', required = True)
    p_export = sub.add_parser('export', help = 'write the release files from the server search DBs')
    p_export.add_argument('--blast_db', required = True, help = 'folder of the search DBs (dirname of mmseqs2_db_path)')
    p_export.add_argument('--out', required = True)
    p_export.add_argument('--parts', default = ','.join(PARTS), help = f'comma separated, of {",".join(PARTS)}')
    p_upload = sub.add_parser('upload', help = 'upload a release folder to Zenodo (draft unless --publish)')
    p_upload.add_argument('--release', required = True)
    p_upload.add_argument('--creator', action = 'append', required = True, help = "'Family, Given'; repeat for more")
    p_upload.add_argument('--new_version_of', default = None, help = 'deposition id of the previous release')
    p_upload.add_argument('--sandbox', action = 'store_true')
    p_upload.add_argument('--publish', action = 'store_true')
    args = parser.parse_args(argv)
    try:
        if args.command == 'export':
            export(args.blast_db, args.out, [part for part in args.parts.split(',') if part])
        else:
            upload(args.release, args.creator, args.new_version_of, args.sandbox, args.publish)
    except DataReleaseError as err:
        print(f'ERROR: {err}', file = sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(cli())
