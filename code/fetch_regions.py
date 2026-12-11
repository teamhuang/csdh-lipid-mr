"""Download only indexed public GWAS and phased-genotype intervals."""
import csv
import gzip
import io
from http.client import IncompleteRead
import struct
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "inputs"
INPUT.mkdir(exist_ok=True)
GLGC = 'https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz'
FINN = 'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_I9_OTHINTRACRA.gz'
KG = 'https://1000genomes.s3.amazonaws.com/release/20130502/'
PANEL = KG + 'integrated_call_samples_v3.20130502.ALL.panel'
# Regions intentionally include flanks around the annotated gene to recover the archived panel.
WINDOWS = {
    'HMGCR': ('5', 74200000, 75150000, 74800000, 75900000),
    'PCSK9': ('1', 55100000, 55950000, 54650000, 55600000),
    'LDLR': ('19', 10830000, 11400000, 10710000, 11300000),
    'NPC1L1': ('7', 44300000, 45020000, 44250000, 44970000),
}

def fetch(url, first=None, last=None):
    header = {'User-Agent': 'Research harmonization audit'}
    suffix = '?v18region=full' if first is None else f'?v18region={first}-{last}'
    if first is not None:
        header['Range'] = f'bytes={first}-{last}'
    for attempt in range(3):
        try:
            with urlopen(Request(url + suffix + f'&attempt={attempt}', headers=header), timeout=40) as response:
                try:
                    result = response.read()
                except IncompleteRead as error:
                    result = error.partial
                    expected = int(response.headers["Content-Length"])
                    begin = first or 0
                    if not result or len(result) >= expected:
                        raise
                    result += fetch(url, begin + len(result), begin + expected - 1)
                if first is not None:
                    content_range = response.headers.get('Content-Range', '')
                    if response.status != 206 or not content_range.startswith(f'bytes {first}-'):
                        raise OSError(f'Server did not honor byte range ({response.status}, {content_range})')
                return result
        except HTTPError as error:
            if error.code in (403, 404, 416) or attempt == 2:
                raise
        except (OSError, IncompleteRead):
            if attempt == 2:
                raise

def bgzf_blocks(data):
    offset = 0
    while offset + 18 <= len(data):
        if data[offset:offset + 2] != b'\x1f\x8b':
            raise ValueError(f'Invalid BGZF block at {offset}')
        size = struct.unpack_from('<H', data, offset + 16)[0] + 1
        if offset + size > len(data):
            break
        yield offset, gzip.decompress(data[offset:offset + size])
        offset += size

@lru_cache
def index(url):
    raw = io.BytesIO(gzip.decompress(fetch(url + '.tbi')))
    if raw.read(4) != b'TBI\x01':
        raise ValueError(url)
    n, fmt, cseq, cstart, cend, meta, skip, names_length = struct.unpack('<8i', raw.read(32))
    names = raw.read(names_length).decode().rstrip('\0').split('\0')
    refs = {}
    for name in names:
        bins = {}
        for _ in range(struct.unpack('<i', raw.read(4))[0]):
            identity, count = struct.unpack('<Ii', raw.read(8))
            bins[identity] = [struct.unpack('<QQ', raw.read(16)) for _ in range(count)]
        count = struct.unpack('<i', raw.read(4))[0]
        refs[name] = bins, struct.unpack(f'<{count}Q', raw.read(count * 8))
    return cseq, cstart, refs

def slots(beg, end):
    yield 0
    for offset, shift in [(1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)]:
        yield from range(offset + (beg >> shift), offset + ((end - 1) >> shift) + 1)

@lru_cache
def header(url):
    data = b''.join(x for _, x in bgzf_blocks(fetch(url, 0, 160000))).decode(errors='replace')
    if data.startswith('##'):
        return next(s for s in data.splitlines() if s.startswith('#CHROM'))
    return data.splitlines()[0]

def slice_region(url, chrom, start, stop):
    seq, pos, refs = index(url)
    key = next(k for k in (chrom, 'chr' + chrom) if k in refs)
    bins, linear = refs[key]
    minimum = linear[min((start - 1) >> 14, len(linear) - 1)] if linear else 0
    chunks = sorted((max(a, minimum), b) for slot in slots(start - 1, stop)
                    for a, b in bins.get(slot, []) if b > minimum)
    merged = []
    for a, b in chunks:
        if merged and (a >> 16) <= (merged[-1][1] >> 16):
            merged[-1][1] = max(b, merged[-1][1])
        else:
            merged.append([a, b])
    records = []
    for lo, hi in merged:
        first, last = lo >> 16, hi >> 16
        if last == first and lo & 65535 == hi & 65535:
            continue
        data = fetch(url, first, last + 65535)
        buf = []
        for relative, block in bgzf_blocks(data):
            block_start = first + relative
            if block_start > last:
                break
            left = lo & 65535 if block_start == first else 0
            right = hi & 65535 if block_start == last else len(block)
            buf.append(block[left:right])
        for line in b''.join(buf).splitlines():
            fields = line.split(b'\t', max(seq, pos))
            if len(fields) > max(seq, pos) and fields[seq - 1].decode() == key:
                try:
                    position = int(fields[pos - 1])
                except ValueError:
                    continue
                if start <= position <= stop:
                    records.append(line)
    return list(dict.fromkeys(records))

def vcf_url(chrom):
    return KG + f'ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz'

def extract(dataset, gene):
    chrom, left37, right37, left38, right38 = WINDOWS[gene]
    url, left, right = {
        'glgc': (GLGC, left37, right37),
        'finn': (FINN, left38, right38),
        'kg': (vcf_url(chrom), left37, right37),
    }[dataset]
    path = INPUT / f'{dataset}_{gene}.tsv.gz'
    if path.exists():
        return
    records = slice_region(url, chrom, left, right)
    if not records:
        raise ValueError(f'No records for {dataset}, {gene}')
    target = path.with_suffix('.partial')
    if dataset == 'kg':
        columns = header(url).split('\t')
        pop = list(csv.DictReader(io.StringIO(fetch(PANEL).decode()), delimiter='\t'))
        european = {r['sample'] for r in pop if r['super_pop'] == 'EUR'}
        pick = [i for i, name in enumerate(columns) if i < 9 or name in european]
        assert len(pick) == 512, len(pick)
        with gzip.open(target, 'wt', encoding='utf-8', newline='\n') as stream:
            stream.write('\t'.join(columns[i] for i in pick) + '\n')
            for record in records:
                row = record.decode().split('\t')
                if len(row[3]) == len(row[4]) == 1 and row[2] != '.':
                    stream.write('\t'.join(row[i] for i in pick) + '\n')
    else:
        with gzip.open(target, 'wb') as stream:
            stream.write(header(url).encode() + b'\n')
            stream.write(b'\n'.join(records) + b'\n')
    target.replace(path)
    print(dataset, gene, len(records), flush=True)

if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=8) as workers:
        tasks = {(dataset, gene): workers.submit(extract, dataset, gene)
                 for dataset in ('glgc', 'finn', 'kg') for gene in WINDOWS}
        failed = []
        for job, task in tasks.items():
            try:
                task.result()
            except Exception as error:
                failed.append((job, repr(error)))
                print(job, repr(error), flush=True)
    if failed:
        raise SystemExit(1)

