"""Direct Sylvester evaluation, independent of the quotient and coloring."""
import csv
from collections import defaultdict
from itertools import combinations_with_replacement as words
import json
from math import comb
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

parent = Path('../multiset_dictionary_20261214')
sys.path.insert(0,str(parent.resolve()))
from test_dictionary import annihilators, N, evaluate, combine, packed, rank, sylvester, mul


def lower(fibers,points,pool,exe):
    left,right = ({0,1,5,12},{4,8,10,11})
    domain = lambda group:set().union(*(fibers[t] for t in group))
    assert not domain(left)&domain(right)
    active = left|right
    assert sum(58-len(fibers[t]) for t in active)==18
    sites = sorted(domain(active))
    assert len(sites)==212
    for triple in [(1,5,12),(4,8,11)]:
        assert sum(sum(p in fibers[t] for t in triple)>=2 for p in sites)==58
    indices = [points.index(p) for p in sites]
    rows = [bytes(v[i] for i in indices) for v in pool[:comb(12,3)]]
    checks = list(annihilators(rows,len(indices)))
    assert len(checks)==17
    data = []
    for p,v in zip(sites,zip(*checks),strict=True):
        data.extend([sum(1<<t for t in active if p in fibers[t]),*v])
    report = subprocess.check_output([exe],input=' '.join(map(str,data)),text=True)
    print('degree nine',report.strip())


def audit(dest,exe):
    triples = list(words(range(13),3))
    points = [((a+b+c)%13,(a*b+a*c+b*c)%13,a*b*c%13) for a,b,c in triples]
    assert len(set(points))==N
    fibers = [{p for s,p in zip(triples,points) if not sylvester(s,t)} for t in range(13)]
    mons = [w for d in range(11) for w in words(range(3),d)]
    pool = [evaluate(u,list(zip(*points))) for u in mons]
    lower(fibers,points,pool,exe)


if __name__=='__main__':
    audit(Path(sys.argv[1]),sys.argv[2])
