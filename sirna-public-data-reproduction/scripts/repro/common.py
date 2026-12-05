from pathlib import Path
import hashlib
import importlib.metadata
import json
import math
import platform
import re


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if hasattr(value, 'item'):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(clean(value), indent=2, ensure_ascii=False, allow_nan=False), encoding='utf-8')


def load_config(path):
    path = Path(path).resolve()
    cfg = json.loads(path.read_text(encoding='utf-8'))
    if cfg.get('adapter') not in {'cytosolquant', 'rnaseq'}:
        raise ValueError('adapter must be cytosolquant or rnaseq')
    if not cfg.get('source', {}).get('anchor_figure'):
        raise ValueError('source.anchor_figure is required')
    entries=cfg.get('sequences',[]) if cfg['adapter']=='cytosolquant' else cfg.get('contrasts',[])
    names=[row.get('name','') for row in entries]
    if len(set(names))!=len(names) or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,63}',name) for name in names):
        raise ValueError('Sequence/contrast names must be unique filename-safe identifiers')
    cfg['_config_dir'] = path.parent
    return cfg


def config_file(cfg, key):
    return (cfg['_config_dir'] / cfg[key]).resolve()


def child(root, relative):
    # Reject platform-dependent absolute paths and traversal, including Windows paths on Unix.
    if '\\' in relative or re.match(r'^[A-Za-z]:', relative):
        raise ValueError('Use a relative POSIX path in manifests')
    root = Path(root).resolve()
    result = (root / relative).resolve()
    if result == root or not result.is_relative_to(root):
        raise ValueError('File path escapes the data directory')
    return result


def fresh_directory(path):
    path = Path(path).resolve()
    if path.exists():
        raise FileExistsError(f'Choose a new output directory: {path.name}')
    path.mkdir(parents=True)
    return path


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def versions(packages):
    result = {'python': platform.python_version(), 'packages': {}}
    for name in packages:
        try:
            result['packages'][name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            result['packages'][name] = 'not installed'
    return result
