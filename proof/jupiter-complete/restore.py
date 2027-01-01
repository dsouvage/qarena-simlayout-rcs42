"""Reassemble the exact JUPITER certificate data using the Python standard library."""
from hashlib import sha256
from pathlib import Path
import json
import lzma
import struct
import zlib

here = Path(__file__).resolve().parent
packed = here / 'packed'

def digest(b):
    return sha256(b).hexdigest()

def read(name):
    return lzma.decompress((packed / (name + '.xz')).read_bytes())

def full_prices():
    # Each independent tree has a four-tuple at a split and five entries at a leaf.
    # A 1 in the shape stream consumes one record in each leaf stream.
    streams = {k: iter(read(k).splitlines()) for k in
               ('window', 'order', 'cliquePrices', 'indices', 'mix', 'literal', 'delta')}
    base = struct.iter_unpack('<355i', read('base'))

    def item(k):
        return json.loads(next(streams[k]))

    def tree(shape):
        if shape is None:
            return None
        if shape == 1:
            V, y = item('window'), next(base)
            order, tolls = item('order'), item('cliquePrices')
            regions = []
            for r in item('indices'):
                w = item('mix')
                c = item('literal' if w is None else 'delta')
                regions.append([r, [w, c]])
            return [V, y, order, tolls, regions]
        i, s, a, b = shape
        return [i, s, tree(a), tree(b)]

    headers = iter(read('prefix').splitlines(keepends=True))
    shapes = iter(read('shape').splitlines())
    answer = bytearray()
    for flag in read('pattern'):
        if not flag:
            answer.extend(next(headers))
            continue
        record = ['tree', tree(json.loads(next(shapes)))]
        answer.extend(json.dumps(record, separators=(',', ':')).encode() + b'\n')
    if next(base, None) is not None or any(next(it, None) is not None for it in streams.values()):
        raise ValueError('extra payload')
    return answer

def restore():
    listing = (packed / 'index.json').read_bytes()
    if digest(listing) != 'e13c61f36dcebec0d2bac42101804597e11855c8f2a7e47577d4ed86a70d71f1':
        raise ValueError('damaged index')
    order, expected = json.loads(listing)

    def target(name):
        p = (here / name).resolve()
        if not p.is_relative_to(here) or p == here:
            raise ValueError('nonlocal path')
        return p

    def deliver(name, raw, compress, decompress):
        if digest(raw) != expected[name]:
            raise ValueError('data digest ' + name)
        p = target(name)
        if not p.is_file():
            p.parent.mkdir(parents=True, exist_ok=True)
            with p.open('xb') as out:
                out.write(compress(raw))
        if digest(decompress(p.read_bytes())) != expected[name]:
            raise ValueError('round trip ' + name)

    # Check all original programs, guides, witnesses and official files first.
    for name, value in expected.items():
        if not name.endswith(('.zlib', '.xz')) and digest(target(name).read_bytes()) != value:
            raise ValueError('file digest ' + name)
    data = read('blocks')
    start = 0
    for name, n in order:
        if not name.endswith('.zlib'):
            raise ValueError('unexpected block')
        deliver(name, data[start:start+n], zlib.compress, zlib.decompress)
        start += n
    if start != len(data):
        raise ValueError('length mismatch')
    del data
    deliver('full-prices.xz', full_prices(), lambda b: lzma.compress(b, preset=1), lzma.decompress)
    # Compression output may vary with the system libraries. The original verifier
    # also checks a digest of the compressed copy at each launch.
    manifest = ''.join(digest(target(n).read_bytes()) + '  ' + n + '\n' for n in expected)
    (here / 'SHA256SUMS').write_text(manifest, encoding='utf8')
    print('Verified all', len(expected), 'original payloads. Next run python -I -B verify_total.py')

if __name__ == '__main__':
    restore()
