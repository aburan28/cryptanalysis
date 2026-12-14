"""Change only the equations. Columns are coefficient vectors in the affine basis."""
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import sys

parent = Path(__file__).resolve().parent.parent/'multiset_frontier_20261214'
sys.path.insert(0,str(parent))
import complete
import construct
import fixed
from test_frontier import digest, read

INV = [0]+[pow(i,-1,13) for i in range(1,13)]


def inputs(dest):
    source = dest/'actions.jsonl'
    tables = construct.construct(source,read(parent/'plans.json'))
    assert digest(tables)==(parent/'outputs.sha256').read_text().splitlines()[3].split()[0]
    with source.open() as stream:
        data = [json.loads(next(stream)) for _ in range(13)]
    base = Path(fixed.__file__).parent
    banks = read(base/'formulas.json')
    refs,_ = fixed.apply(data,banks)
    assert digest(refs)==(base/'outputs.sha256').read_text().splitlines()[1].split()[0]
    for r in refs:
        if r['D']==2:
            tables.append(dict(r,index='linear',p=banks['linear'][:r['a']]))
    return tables


def insert(piv,source):
    row = source.copy()
    while row:
        j = max(row)
        if j not in piv:
            inv = INV[row[j]]
            piv[j] = {k:c*inv%13 for k,c in row.items()}
            return True
        factor = row[j]
        for k,c in piv[j].items():
            y = (row.get(k,0)-factor*c)%13
            if y:
                row[k]=y
            else:
                row.pop(k,None)
    return False


def compress(cols):
    tiny = []
    seen = {}
    for j,v in enumerate(cols):
        lead = next((c for c in v if c),0)
        if not lead:
            tiny.append({j:1})
            continue
        a = INV[lead]
        key = bytes(x*a%13 for x in v)
        if key in seen:
            i,b = seen[key]
            tiny.append({i:13-b,j:a})
        else:
            seen[key] = j,a
    return tiny,[j for j,_ in seen.values()]


def collisions(exe,cols,ids):
    data = bytes([len(cols[0])])+b''.join(bytes(cols[j]) for j in ids)
    raw = subprocess.check_output([str(exe)],input=data)
    for line in raw.splitlines():
        r = {}
        it = iter(map(int,line.split()))
        for i,c in zip(it,it):
            j = ids[i]
            r[j] = (r.get(j,0)+c)%13
        yield {j:x for j,x in r.items() if x}


def solve(exe,table):
    n = len(table['tails'])
    m = len(table['rows'])
    cols = [[int(i==j) for j in range(n)] for i in range(n)]
    cols.extend(v for _,v in table['rows'])
    tiny,ids = compress(cols)
    candidates = tiny+list(collisions(exe,cols,ids))
    raw_count = len(candidates)-len(tiny)
    simple = sum(map(len,tiny))
    for j in ids[n:]:
        r = {i:13-c for i,c in enumerate(cols[j]) if c}
        r[j]=1
        candidates.append(r)
        simple += len(r)
    rows = []
    piv = {}
    for r in sorted(candidates,key=len):
        if insert(piv,r):
            rows.append(r)
        if len(rows)==m:
            break
    assert len(rows)==m and min(piv)==n
    hist = Counter(map(len,rows))
    ranks = [sum(hist[k] for k in range(1,j+1)) for j in range(1,5)]
    lower = 5*m-sum(ranks)
    old = m+sum(bool(c) for v in cols[n:] for c in v)
    result = [n,m,len(ids),raw_count,*ranks,lower,old,simple,sum(map(len,rows))]
    return rows,result


def run(dest):
    data = []
    with (dest/'costs.csv').open('w') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow('plan t n m classes collisions r1 r2 r3 r4 lower old simple new'.split())
        for table in inputs(dest):
            rows,result = solve(dest/'short',table)
            writer.writerow([table['index'],table['t'],*result])
            data.append([sorted(r.items()) for r in rows])
    complete.seven.nested.save(dest,'rows.json',data)


if __name__=='__main__':
    run(Path(sys.argv[1]))
