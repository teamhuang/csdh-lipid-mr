"""Recover the public EUR PheCode 430.3 member without downloading the full tar."""
import gzip
import re
from concurrent.futures import ThreadPoolExecutor

from fetch_regions import INPUT, fetch

TAR = 'https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/analyses/GIA/phs002453.MVP_R4.1000G_AGR.GIA.PheCodes_CirculatorySystem_batch2.analysis-PI.MULTI.tar'
NAME = 'MVP_R4.1000G_AGR.Phe_430_3.EUR.GIA.dbGaP.txt.gz'
def locate(member):
    toc = fetch(TAR + '.table_of_contents.txt').decode()
    cursor = 0
    for line in toc.splitlines():
        m = re.search(r' (\d+) \d{4}-\d{2}-\d{2} \d\d:\d\d (.+)$', line)
        if not m:
            raise ValueError(line)
        size, name = int(m[1]), m[2]
        if len(name.encode()) > 100:
            cursor += 1024
        if name.endswith('/' + member):
            header = fetch(TAR, cursor, cursor + 511)
            prefix = header[345:500].split(b'\0')[0]
            short = header[:100].split(b'\0')[0]
            observed = (prefix + b'/' if prefix else b'') + short
            if observed != name.encode()[:100] or fetch(TAR, cursor - 512, cursor - 1).split(b"\0")[0] != name.encode():
                raise ValueError(f'Tar offset check failed, expected {member}, got {observed!r}')
            assert int(header[124:136].strip(b'\0 '), 8) == size
            return cursor + 512, size
        cursor += 512 + ((size + 511) // 512) * 512
    raise ValueError('Expected download member missing from index')

# A BGZF member can be searched by sorted chromosomal coordinate using byte ranges.
from fetch_regions import WINDOWS, bgzf_blocks

SIGNATURE = b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00'

def coordinate(line):
    fields = line.split(b'\t', 3)
    if len(fields) < 4:
        return None
    try:
        return int(fields[1]), int(fields[2])
    except ValueError:
        return None

def sample(offset, length, mid):
    raw = fetch(TAR, offset + mid, offset + min(length - 1, mid + 196607))
    position = raw.find(SIGNATURE)
    if position < 0:
        raise ValueError(f'No complete BGZF start near byte {mid}')
    data = b''.join(block for _, block in bgzf_blocks(raw[position:]))
    first_complete = next((coordinate(line) for line in data.split(b'\n')[1:-1] if coordinate(line) is not None), None)
    if first_complete is None:
        raise ValueError(f'No coordinate near byte {mid}')
    return first_complete, mid + position

def search(offset, length, target):
    lo = 0
    hi = length - 196608
    while hi - lo > 131072:
        mid = (lo + hi) // 2
        key, block = sample(offset, length, mid)
        if key < target:
            lo = mid + 1
        else:
            hi = mid
    return max(0, lo - 196608), min(length - 1, hi + 196608)

def region(offset, length, gene):
    chrom, left37, right37, left38, right38 = WINDOWS[gene]
    chrom = int(chrom)
    lower = chrom, min(left37, left38)
    upper = chrom, max(right37, right38)
    a, _ = search(offset, length, lower)
    _, b = search(offset, length, upper)
    collected = bytearray()
    while a <= b:
        last = min(b, a + 1048575)
        collected.extend(fetch(TAR, offset + a, offset + last))
        a = last + 1
    start = collected.find(SIGNATURE)
    if start < 0:
        raise ValueError('No BGZF start in selected region')
    lines = b''.join(block for _, block in bgzf_blocks(collected[start:])).split(b'\n')[1:-1]
    results = [line for line in lines if (key := coordinate(line)) is not None and lower <= key <= upper]
    if not results or not coordinate(lines[-1]) or coordinate(lines[-1]) < upper:
        raise ValueError(f'Insufficient BGZF coverage for {gene}')
    print(f'MVP regional {gene}: {len(results)}', flush=True)
    return results

if __name__ == '__main__':
    out = INPUT / 'mvp_panel.tsv.gz'
    if not out.exists():
        offset, size = locate(NAME)
        print(f'MVP member offset {offset}, size {size}', flush=True)
        raw = fetch(TAR, offset, offset + 65535)
        assert raw.startswith(SIGNATURE)
        header = next(bgzf_blocks(raw))[1].splitlines()[0]
        with ThreadPoolExecutor(max_workers=4) as pool:
            collected = list(pool.map(lambda gene: region(offset, size, gene), WINDOWS))
        partial = out.with_suffix('.partial')
        with gzip.open(partial, 'wb') as stream:
            stream.write(header + b'\n')
            records = list(dict.fromkeys(row for group in collected for row in group))
            stream.write(b'\n'.join(records) + b'\n')
        partial.replace(out)
        print(f'MVP regional input: {len(records)} rows', flush=True)
