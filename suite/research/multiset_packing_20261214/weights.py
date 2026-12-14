from scan import *
masks,_=incidence(Path(sys.argv[1]))
points=sorted(masks)
z=dual(points,9)
assert len(z[points[0]])<=100
for p in points:
    print(masks[p],*z[p].ljust(100,b'\0'))
