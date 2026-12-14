from pathlib import Path
from collections import Counter
import sys
m=list(map(int,Path('/tmp/T783/extra/masks').read_text().split()))
for f in sys.argv[1:]:
    rows=[list(map(int,row.split()))[1:] for row in Path(f).read_text().splitlines()]
    s=[sum(m[i] for i in row) for row in rows]
    print(f)
    for part in [s[1:17],s[17:30],s[30:]]:
        print(Counter(part),sum((a&716).bit_count() for a in part))
    for row,q in zip(rows[30:],s[30:]):
        print(q,' '.join(map(str,row)))
