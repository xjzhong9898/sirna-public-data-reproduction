#!/usr/bin/env python3
"""Plan, acquire, audit and reproduce the supported public siRNA datasets."""
import argparse
from pathlib import Path
import json
import sys
import traceback
from repro.common import load_config, config_file, fresh_directory, write_json, versions, sha256
from repro.acquire import manifest, audit, fetch, manual_instructions


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['plan', 'fetch', 'audit', 'run'])
    parser.add_argument('--config', required=True, type=Path)
    parser.add_argument('--data-root', type=Path, default=Path('data'))
    parser.add_argument('--output', type=Path)
    parser.add_argument('--max-download-bytes', type=int, default=250_000_000)
    args = parser.parse_args(argv)
    cfg = load_config(args.config)
    obj = manifest(config_file(cfg, 'manifest'))
    if args.command == 'plan':
        print(json.dumps({'adapter': cfg['adapter'], 'files': len(obj['files']), 'download_bytes': sum(r['bytes'] for r in obj['files']), 'source': cfg['source'], 'data_root': str(args.data_root), 'manual_fallback': 'Use the manifest URLs and paths, then run audit.'}, indent=2))
        return 0
    report = fetch(obj, args.data_root, args.max_download_bytes) if args.command == 'fetch' else audit(obj, args.data_root)
    if args.command != 'run':
        print(json.dumps(report, indent=2))
    if any(r['status'] != 'verified' for r in report):
        print(manual_instructions(obj, args.data_root, report), file=sys.stderr)
        return 2
    if args.command != 'run':
        return 0
    if args.output is None:
        parser.error('run requires --output pointing to a new directory')
    out = fresh_directory(args.output)
    write_json(out/'input_audit.json', report)
    write_json(out/'configuration.json', {k:v for k,v in cfg.items() if not k.startswith('_')})
    provenance = {'adapter': cfg['adapter'], 'config_sha256': sha256(args.config), 'source': cfg['source'], 'seed': cfg.get('seed'), **versions(['numpy','pandas','scipy','matplotlib','pydeseq2','anndata','scikit-learn'])}
    write_json(out/'provenance.json', provenance)
    try:
        if cfg['adapter'] == 'cytosolquant':
            from repro.cytosol import run
        else:
            from repro.rnaseq import run
        run(cfg, args.data_root.resolve(), out)
        write_json(out/'run_status.json', {'status':'completed'})
    except Exception as exc:
        write_json(out/'run_status.json', {'status':'failed','error':str(exc)})
        raise
    print('Completed:', out)
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, FileNotFoundError, FileExistsError) as exc:
        print('ERROR:', exc, file=sys.stderr)
        raise SystemExit(2)
