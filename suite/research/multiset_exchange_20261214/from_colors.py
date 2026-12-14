from pathlib import Path
import sys
m=list(map(int,Path(sys.argv[1]).read_text().split()))
for line in Path(sys.argv[2]).read_text().splitlines():
    a=[-1]*13
    for p in list(map(int,line.split()))[1:]:
        for t in range(13):
            if m[p]>>t&1:
                assert a[t]==-1
                a[t]=p
    print(*a)
