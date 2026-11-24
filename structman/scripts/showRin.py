"""`structman show <id>`: the stored RINs of a PDB entry as an interactive HTML page.

    structman show 1ABC              every assembly of the entry, one tab each
    structman show 1ABC-2            one assembly
    structman show 1ABC-2:A          one chain, with its interaction partners (also --chain A,B)
    structman show path/x.rin.zst    any RIN file

The RINs come from RINdb_assemblies next to rin_db_path (structman update rindb); --db points
elsewhere. Options: -o page path (default ./<query>_rin.html), --families hbond,ionic,... to limit
what is embedded, --export cyjs|graphml to also write the network for Cytoscape desktop
(one file per assembly).
"""

import argparse
import glob
import os
import sys

from structman.lib import mmcifParser
from structman.lib.rin_engine import storage, visualize

USAGE = __doc__


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog = 'structman show', description = 'Interactive view of stored RINs.')
    parser.add_argument('query', help = 'PDB id (1ABC), assembly (1ABC-2), with :chain, or a .rin.zst file')
    parser.add_argument('-o', '--out', default = None, help = 'HTML file to write (default ./<query>_rin.html)')
    parser.add_argument('--chain', default = None, help = 'comma separated chains to show (with their partners)')
    parser.add_argument('--families', default = None, help = 'comma separated interaction families (default all)')
    parser.add_argument('--export', choices = ('cyjs', 'graphml'), default = None, help = 'also write the network for Cytoscape desktop')
    parser.add_argument('--db', default = None, help = 'RIN database folder (default RINdb_assemblies next to rin_db_path)')
    return parser


def _db_folder(args, config) -> str | None:
    if args.db:
        return args.db
    rin_db_path = getattr(config, 'rin_db_path', None) if config is not None else None
    if not rin_db_path:
        return None
    from structman.scripts.createAssemblyRinDb import rin_db_folder
    return rin_db_folder(rin_db_path)


def _not_found(query: str, db_folder: str | None, config) -> str:
    if not db_folder:
        return 'No RIN database configured: set rin_db_path in the config or use --db.'
    if not os.path.isdir(db_folder):
        return f'There is no RIN database at {db_folder} (structman update rindb builds it).'
    pdb_id, assembly_nr, _ = visualize.parse_query(query)
    if pdb_id is None:
        return f'{query!r} is neither a PDB id (1ABC, 1ABC-2, 1ABC-2:A) nor a .rin.zst file.'
    pdb_path = getattr(config, 'pdb_path', None) if config is not None else None
    if pdb_path:
        pattern = mmcifParser.assembly_file_path(pdb_path, pdb_id, assembly_nr or 1)
        if assembly_nr is None:
            pattern = pattern.replace('-assembly1.cif.gz', '-assembly*.cif.gz')
        if glob.glob(pattern):
            return (f'{query}: the assembly files are in the local PDB, but there is no RIN for them in {db_folder} yet '
                    f'(structman update rindb computes the missing ones).')
    return f'No RIN of {query} in {db_folder}.'


def main(argv: list[str], config = None) -> int:
    args = _parser().parse_args(argv)
    db_folder = _db_folder(args, config)
    found, query_chain = visualize.find_rin_files(db_folder, args.query)
    if not found:
        print(_not_found(args.query, db_folder, config), file = sys.stderr)
        return 1

    chains = [c for c in (args.chain or '').split(',') if c] or ([query_chain] if query_chain else None)
    families = [f for f in (args.families or '').split(',') if f] or None
    payloads = []
    for structure_id, path in found:
        try:
            document = storage.read_rin(path)
        except Exception as e:
            print(f'Cannot read {path}: {type(e).__name__}: {e}', file = sys.stderr)
            return 1
        size = visualize.core_size(document, chains)
        if size > visualize.MAX_PAGE_NODES:
            sizes = visualize.kept_chain_sizes(document)
            largest = ', '.join(f'{chain} ({n})' for chain, n in list(sizes.items())[:12])
            print(f'{structure_id}: {size} residues in {len(sizes) if not chains else len(chains)} chains, too many for one page '
                  f'(limit {visualize.MAX_PAGE_NODES}). Choose chains, e.g. structman show {structure_id}:{next(iter(sizes))} '
                  f'or --chain A,B. Largest chains: {largest}', file = sys.stderr)
            continue
        try:
            payload = visualize.network_payload(document, chains = chains, families = families)
        except ValueError as e:
            if len(found) > 1 and chains:
                print(f'{structure_id}: {e} - left out', file = sys.stderr)
                continue
            print(f'{structure_id}: {e}', file = sys.stderr)
            return 1
        payload['id'] = payload['id'] or structure_id
        payloads.append(payload)
        print(visualize.summary_text(payload))
        core = sum(1 for node in payload['nodes'] if node[5])
        if core > visualize.LARGE_NETWORK_NODES:
            print(f'  large network: the page starts without chains selected; pick them on the left (or use --chain)')
    if not payloads:
        return 1

    stem = args.query if not args.query.endswith(storage.SUFFIX) else os.path.basename(args.query)[:-len(storage.SUFFIX)]
    stem = stem.upper().replace(':', '_') if not args.query.endswith(storage.SUFFIX) else stem
    out = args.out or f'{stem}_rin.html'
    with open(out, 'w') as f:
        f.write(visualize.render_html(payloads, stem))
    print(f'\nWritten: {os.path.abspath(out)} (open it in a browser; Cytoscape.js is loaded from the web)')

    if args.export:
        base = out[:-5] if out.endswith('.html') else out
        for payload in payloads:
            path = f'{base}_{payload["id"]}.{args.export}' if len(payloads) > 1 else f'{base}.{args.export}'
            visualize.write_export(payload, path, args.export)
            print(f'Written: {os.path.abspath(path)}')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
