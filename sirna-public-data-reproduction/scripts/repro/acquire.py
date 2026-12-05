from pathlib import Path
import gzip
import hashlib
import json
import os
import time
import urllib.request
import uuid
from .common import child, write_json


def manifest(path):
    obj = json.loads(Path(path).read_text(encoding='utf-8'))
    rows = obj['files']
    names = [r['path'] for r in rows]
    if not rows or len(names) != len(set(names)):
        raise ValueError('Manifest must have unique nonempty file paths')
    for row in rows:
        child(Path.cwd(), row['path'])
        if not row['url'].startswith('https://'):
            raise ValueError('Download URLs must use HTTPS')
        if int(row['bytes']) <= 0 or len(row['sha256']) != 64:
            raise ValueError('Each file requires positive bytes and a SHA256 digest')
    return obj


def verify(path, row):
    path = Path(path)
    if path.stat().st_size != row['bytes']:
        raise ValueError('Byte count mismatch: ' + row['path'])
    sha = hashlib.sha256()
    git = hashlib.sha1(b'blob ' + str(row['bytes']).encode() + b'\0')
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            sha.update(block)
            git.update(block)
    if sha.hexdigest() != row['sha256']:
        raise ValueError('SHA256 mismatch: ' + row['path'])
    if row.get('git_blob_sha1') and git.hexdigest() != row['git_blob_sha1']:
        raise ValueError('Git blob checksum mismatch: ' + row['path'])
    if row['path'].endswith('.gz'):
        with gzip.open(path, 'rb') as stream:
            for _ in iter(lambda: stream.read(1024 * 1024), b''):
                pass
    return {'path': row['path'], 'bytes': row['bytes'], 'sha256': sha.hexdigest(), 'status': 'verified'}


def audit(obj, root):
    result = []
    for row in obj['files']:
        try:
            result.append(verify(child(root, row['path']), row))
        except (OSError, ValueError, EOFError) as exc:
            result.append({'path': row['path'], 'status': 'failed', 'error': str(exc)})
    return result


def fetch(obj, root, max_bytes=250_000_000, attempts=3):
    if sum(r['bytes'] for r in obj['files']) > max_bytes:
        raise ValueError('Manifest exceeds the download budget; inspect the plan before increasing it')
    results = []
    for row in obj['files']:
        dest = child(root, row['path'])
        if dest.exists():
            try:
                results.append(verify(dest, row))
            except (OSError, ValueError, EOFError) as exc:
                results.append({'path':row['path'],'status':'failed','url':row['url'],'error':str(exc)})
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        part = dest.with_name(dest.name + '.' + uuid.uuid4().hex + '.part')
        error = None
        for attempt in range(attempts):
            try:
                req = urllib.request.Request(row['url'], headers={'User-Agent': 'siRNA-public-data-reproduction/1.0'})
                with urllib.request.urlopen(req, timeout=60) as source, part.open('wb') as target:
                    size = 0
                    while block := source.read(1024 * 1024):
                        size += len(block)
                        if size > row['bytes']:
                            raise ValueError('Response exceeds declared size')
                        target.write(block)
                verify(part, row)
                # Never replace an existing file, including a file added while the request was running.
                os.link(part,dest)
                results.append(verify(dest, row))
                error = None
                break
            except Exception as exc:
                error = str(exc)
                if attempt + 1 < attempts:
                    time.sleep(min(attempt + 1, 2))
            finally:
                if part.exists():
                    part.unlink()
        if error:
            results.append({'path': row['path'], 'status': 'failed', 'url': row['url'], 'error': error})
    return results


def manual_instructions(obj, root, report):
    failed = {r['path'] for r in report if r['status'] != 'verified'}
    return '\n'.join(f"{r['url']}\n  save as: {child(root, r['path'])}\n  bytes: {r['bytes']}\n  sha256: {r['sha256']}" for r in obj['files'] if r['path'] in failed)
