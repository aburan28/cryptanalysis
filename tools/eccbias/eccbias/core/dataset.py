"""Datasets: a directory per source with a meta.json and gzipped JSON-lines key files.

meta.json:
    {"source": {"category": "Library", "name": "OpenSSL", "version": "3.0.13", "curve": "P-256",
                "generator": "openssl-cli", "group": "3"},
     "files": [{"name": "keys.jsonl.gz", "records": 1000, "sha256": "..."}],
     "format": "jsonl", "compressed": true}

Keys are stored as ECKey.export_dict (hex scalars). `dist.json` files written by `eccbias dist` sit
next to the meta.json they describe, so a tree of distributions carries no key material and can be
shared (RSABias follows the same rule).
"""

import gzip
import hashlib
import json
import os

from eccbias.core.key import ECKey


class DataSetException(Exception):
    pass


class Source:

    FIELDS = ('category', 'name', 'version', 'curve', 'generator', 'group', 'notes', 'order')

    def __init__(self, **kw):
        for f in self.FIELDS:
            setattr(self, f, kw.get(f))
        self.extra = {k: v for k, v in kw.items() if k not in self.FIELDS}

    def to_dict(self):
        d = {f: getattr(self, f) for f in self.FIELDS if getattr(self, f) is not None}
        d.update(self.extra)
        return d

    def _parts(self):
        # the generator distinguishes two ways of driving one library (openssl-genpkey vs openssl-ecparam,
        # python-ecdsa vs python-ecdsa-rfc6979), which share the scalar generator but not the rest
        return [str(x) for x in (self.category, self.name, self.version, self.generator, self.curve) if x]

    def full_name(self):
        """'<category> <name> <version> <generator> <curve>', the label in groups.json and dendrograms."""
        return ' '.join(self._parts())

    def path(self):
        return os.path.join(*[p.replace('/', '_').replace(' ', '_').replace('(', '').replace(')', '')
                              for p in self._parts()])


class DataSet:

    def __init__(self, path, meta):
        self.path = path
        self.meta = meta
        self.source = Source(**meta.get('source', {}))

    @staticmethod
    def load(path):
        with open(os.path.join(path, 'meta.json')) as f:
            return DataSet(path, json.load(f))

    @staticmethod
    def find(root):
        """All datasets under root, sorted by path."""
        out = []
        if os.path.isfile(os.path.join(root, 'meta.json')):
            return [DataSet.load(root)]
        for dirpath, dirnames, filenames in os.walk(root, followlinks=True):  # roots assembled from symlinks
            dirnames.sort()
            if 'meta.json' in filenames:
                out.append(DataSet.load(dirpath))
        return out

    def records(self):
        return sum(f.get('records', 0) for f in self.meta.get('files', []))

    def has_keys(self):
        return bool(self.meta.get('files'))

    def dist_path(self, trans_name=None):
        return os.path.join(self.path, 'dist.json' if trans_name is None else 'dist.{}.json'.format(trans_name))

    def iterator(self, verify=False):
        for f in self.meta.get('files', []):
            fp = os.path.join(self.path, f['name'])
            h = hashlib.sha256()
            opener = gzip.open if fp.endswith('.gz') else open
            with opener(fp, 'rb') as fh:
                for line in fh:
                    if verify:
                        h.update(line)
                    line = line.strip()
                    if not line:
                        continue
                    yield ECKey.import_json(line.decode())
            if verify and f.get('sha256') and h.hexdigest() != f['sha256']:
                raise DataSetException('sha256 mismatch for {}'.format(fp))

    def save_meta(self):
        with open(os.path.join(self.path, 'meta.json'), 'w') as f:
            json.dump(self.meta, f, indent=2, sort_keys=True)


class Writer:
    """Writes keys of one source into <root>/<source path>/keys.jsonl.gz and its meta.json."""

    def __init__(self, root, source, compress=True, filename='keys.jsonl'):
        self.source = source
        self.path = os.path.join(root, source.path())
        os.makedirs(self.path, exist_ok=True)
        self.filename = filename + ('.gz' if compress else '')
        self.fp = os.path.join(self.path, self.filename)
        self.fh = gzip.open(self.fp, 'wb') if compress else open(self.fp, 'wb')
        self.hash = hashlib.sha256()
        self.records = 0

    def write(self, key):
        line = (key.export_json() + '\n').encode()
        self.hash.update(line)
        self.fh.write(line)
        self.records += 1

    def close(self):
        self.fh.close()
        meta = {'source': self.source.to_dict(),
                'files': [{'name': self.filename, 'records': self.records, 'sha256': self.hash.hexdigest()}],
                'format': 'jsonl', 'compressed': self.filename.endswith('.gz')}
        with open(os.path.join(self.path, 'meta.json'), 'w') as f:
            json.dump(meta, f, indent=2, sort_keys=True)
        return DataSet(self.path, meta)
