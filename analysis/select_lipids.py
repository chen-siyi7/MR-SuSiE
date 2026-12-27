"""Select lipid instruments from GLGC 2013, additive CHD and the Phase 3 European panel."""
import gzip
import argparse
import csv
import hashlib
import math
import subprocess
import tempfile
import zipfile
from decimal import Decimal
from pathlib import Path

TRAITS = ('LDL', 'HDL', 'TG')
CUT = Decimal('5e-8')

def options():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--glgc', type=Path, required=True, help='Directory containing the three jointGwasMc text files')
    p.add_argument('--chd', type=Path, required=True, help='CAD additive October 2015 ZIP')
    p.add_argument('--ref', type=Path, required=True, help='PLINK reference prefix without file extension')
    p.add_argument('--plink', default='plink', help='PLINK 1.9 executable')
    p.add_argument('--out', type=Path, required=True, help='New directory for local analysis inputs')
    p.add_argument('--check-precision', action='store_true', help='Compare with exact decimal ranking')
    return p.parse_args()


def source(folder, trait):
    name = folder / ('jointGwasMc_' + trait + '.txt')
    return name if name.is_file() else Path(str(name)+'.gz')


def stream(path):
    return gzip.open(path, 'rb') if path.suffix == '.gz' else path.open('rb')


def save(path, header, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def empty_or_number(s):
    return math.nan if s in (b'', b'NA', b'.', b'NR') else float(s)


def digest(path):
    h = hashlib.sha256()
    with stream(path) as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def add(d, key, row):
    if key in d:
        raise ValueError('Multiple records for ' + key.decode())
    d[key] = row


def screen(files, chd, ref, out):
    hits = set()
    scans = []
    for trait, path in files.items():
        count = 0
        with stream(path) as f:
            if next(f).split(b'\t')[1:9] != [b'SNP_hg19', b'rsid', b'A1', b'A2', b'beta', b'se', b'N', b'P-value']:
                raise ValueError('Unexpected GLGC header in ' + str(path))
            for n, line in enumerate(f, 1):
                r = line.split(b'\t')
                if 0 <= empty_or_number(r[8]) <= float(CUT) and r[2] not in (b'NA', b'.', b''):
                    hits.add(r[2])
                    count += 1
        scans.append([trait, n, count])
        print(trait, n, 'records,', count, 'significant', flush=True)
    lipids = []
    for path in files.values():
        d = {}
        with stream(path) as f:
            next(f)
            for line in f:
                r = line.split(b'\t')
                if r[2] in hits:
                    add(d, r[2], (r[1], r[3].upper(), r[4].upper(), empty_or_number(r[5]),
                                   empty_or_number(r[6]), Decimal(r[8].decode())))
        lipids.append(d)
    outcomes = {}
    with zipfile.ZipFile(chd) as z, z.open('cad.add.160614.website.txt') as f:
        header = next(f).split(b'\t')
        if header[:5] != [b'markername', b'chr', b'bp_hg19', b'effect_allele', b'noneffect_allele']:
            raise ValueError('Unexpected CHD header')
        if header[8:10] != [b'beta', b'se_dgc']:
            raise ValueError('Check outcome effect and standard error columns')
        for n, line in enumerate(f, 1):
            snp = line.partition(b'\t')[0]
            if snp in hits:
                r = line.split(b'\t')
                add(outcomes, snp, (b'chr'+r[1]+b':'+r[2], r[3].upper(), r[4].upper(),
                                     empty_or_number(r[8]), empty_or_number(r[9])))
    scans.append(['CHD', n, ''])
    markers = {}
    with Path(str(ref)+'.bim').open('rb') as f:
        for i, line in enumerate(f):
            r = line.split()
            if r[1] in hits:
                add(markers, r[1], (b'chr'+r[0]+b':'+r[3], r[4].upper(), r[5].upper(), i))
    scans.append(['EUR', i+1, ''])
    save(out/'input_counts.csv', ['source','records','rows_with_ID_and_P_le_5e-8'], scans)
    flow = [['Significant for at least one lipid', len(hits)]]
    def valid(row):
        return math.isfinite(row[3]) and math.isfinite(row[4]) and row[4] > 0
    pool = [s for s in lipids[0] if all(s in d and valid(d[s]) for d in lipids)]
    flow.append(['Complete across all three lipids',len(pool)])
    pool = [s for s in pool if s in outcomes and valid(outcomes[s])]
    flow.append(['CHD association available',len(pool)])
    pool = [s for s in pool if s in markers]
    flow.append(['In European reference',len(pool)])
    pool = [s for s in pool if markers[s][1]+markers[s][2] not in (b'AT',b'TA',b'CG',b'GC')]
    flow.append(['Nonpalindromic',len(pool)])
    def aligned(s):
        pos, a, b, _ = markers[s]
        return a != b and {a,b} <= {b'A',b'C',b'G',b'T'} and all(
            d[s][0] == pos and set(d[s][1:3]) == {a,b} for d in lipids+[outcomes])
    pool = [s for s in pool if aligned(s)]
    flow.append(['Matching GRCh37 position and compatible alleles',len(pool)])
    scores = {s:min(d[s][5] for d in lipids) for s in pool}
    if not scores or not all(Decimal(0) <= p <= CUT for p in scores.values()):
        raise ValueError('Check matched candidates and exposure P values')
    print('Eligible variants', len(scores), flush=True)
    return scores, flow, lipids, outcomes, markers, i+1


def select(scores, ref, plink, tmp, precise=False):
    mode = 'decimal_rank' if precise else 'standard'
    prefix = tmp / mode
    ranks = {p:i+1 for i,p in enumerate(sorted(set(scores.values())))}
    with prefix.with_suffix('.tsv').open('w') as f:
        print('SNP\tP',file=f)
        for snp, p in scores.items():
            value = str(ranks[p])+'e-13' if precise else repr(float(p))
            if not 0 <= float(value) <= float(CUT):
                raise ValueError('Encoded score exceeds the clumping threshold')
            print(snp.decode(), value, sep='\t',file=f)
    cmd = [str(plink), '--bfile', str(ref), '--clump', str(prefix.with_suffix('.tsv')),
           '--clump-p1', '5e-8', '--clump-p2', '5e-8', '--clump-kb', '10000',
           '--clump-r2', '0.001', '--threads', '1', '--memory', '2300', '--out', str(prefix)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(result.stderr + result.stdout[-1000:])
    with prefix.with_suffix('.clumped').open('rb') as f:
        header = next(f).split()
        col = header.index(b'SNP')
        leads = [line.split()[col] for line in f if line.strip()]
    lead_set = set(leads)
    kept = [s for s in scores if s in lead_set]
    if len(kept) != len(leads) or not kept:
        raise ValueError('Unexpected PLINK output')
    print(mode, len(kept), 'selected', flush=True)
    return kept


def write_inputs(out, ref, nrows, markers, ids, studies):
    with Path(str(ref)+'.fam').open('rb') as f:
        n = sum(bool(line.strip()) for line in f)
    width = (n+3)//4
    bed = Path(str(ref)+'.bed')
    if n != 503 or bed.stat().st_size != 3 + width*nrows:
        raise ValueError('Expected a matching 503-sample Phase 3 European reference')
    with bed.open('rb') as f, (out/'reference.csv').open('w',newline='') as r, (out/'summary.csv').open('w',newline='') as h:
        if f.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Expected SNP-major PLINK BED')
        ref_writer, summary_writer = csv.writer(r), csv.writer(h)
        ref_writer.writerow(['variant','ref_effect','ref_other','chr','pos'] + ['dose_'+str(i+1) for i in range(n)])
        summary_writer.writerow(['variant','trait','effect_allele','other_allele','beta','se'])
        for s in ids:
            pos, a, b, i = markers[s]
            chrom, bp = pos.decode()[3:].split(':')
            ea, oa = studies[0][s][1:3]
            f.seek(3 + width*i)
            code = (2,None,1,0) if ea == a else (0,None,1,2)
            doses = [code[(v >> j) & 3] for v in f.read(width) for j in (0,2,4,6)][:n]
            if len(doses) != n or None in doses or min(doses) == max(doses):
                raise ValueError('Missing or invariant genotype at ' + s.decode())
            ref_writer.writerow([s.decode(),ea.decode(),oa.decode(),chrom,bp] + doses)
            for trait, study in zip(TRAITS+('outcome',),studies):
                _, effect, other, beta, se = study[s][:5]
                summary_writer.writerow([s.decode(),trait,effect.decode(),other.decode(),beta,se])


def main():
    a = options()
    out = a.out
    paths = {t:source(a.glgc,t) for t in TRAITS}
    version = subprocess.check_output([a.plink,'--version'],text=True).strip()
    if 'PLINK v1.9' not in version:
        raise ValueError('Use PLINK 1.9 for this reconstruction')
    print(version,flush=True)
    out.mkdir(parents=True, exist_ok=False)
    scores,flow,lipids,outcomes,markers,nrows = screen(paths,a.chd,a.ref,out)
    with tempfile.TemporaryDirectory() as tmp:
        selected = select(scores,a.ref,a.plink,Path(tmp))
        if a.check_precision:
            alt = select(scores,a.ref,a.plink,Path(tmp),precise=True)
            print('Shared with exact decimal ranking',len(set(selected)&set(alt)))
    flow.append(['PLINK clumping with 10 Mb window and r2 threshold 0.001',len(selected)])
    save(out/'selection_flow.csv',['stage','distinct_variants'],flow)
    write_inputs(out,a.ref,nrows,markers,selected,lipids+[outcomes])
    ids = out/'lipids.txt'
    ids.write_bytes(b''.join(s+b'\n' for s in selected))
    zeros = sum(p>0 and float(p)==0 for p in scores.values())
    print('Positive minimum P values rounded to zero',zeros)
    print('Ordered ID file SHA-256',digest(ids))
    print('Keep all generated files local under the source data terms.')


if __name__ == '__main__':
    main()
