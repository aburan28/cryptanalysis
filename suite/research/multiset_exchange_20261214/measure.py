from pathlib import Path
import sys,csv
sys.path.insert(0,str(Path('../multiset_balance_20261214').resolve()))
from synthesize import main
from test_balance import audit
from collections import Counter
for src in sys.argv[3:]:
    src=Path(src)
    d=src.parent/('audit-'+src.name)
    d.mkdir(exist_ok=True)
    dest=Path(sys.argv[1])
    main(dest,src,int(sys.argv[2]))
    (d/'scaled.json').write_bytes((dest/'scaled.json').read_bytes())
    audit(d,'/tmp/T782-check')
    def col(f,key):
        with (d/f).open() as stream:return [int(r[key]) for r in csv.DictReader(stream)]
    fw=sum(col('degrees.csv','terms'))
    inv=sum(col('audit.csv','decoder'))
    print(src.name,Counter(col('degrees.csv','degree')),fw,inv,fw+inv+15005,sum(col('audit.csv','nonunit')),sum(x>1 for x in col('degrees.csv','heights')))
