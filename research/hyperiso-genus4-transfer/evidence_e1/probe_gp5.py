from sage.libs.pari import pari
pari.allocatemem(1<<28)
print(pari("my(Q=9, g=ffprimroot(ffgen(Q,'a)), x=g^0); for(k=1,Q-1, my(vv=Vec(lift(x.pol))); print(k, \"  \", x, \"  \", lift(x.pol), \"  \", vv, \"  \", sum(j=1,#vv,vv[j]*3^(j-1))); x=x*g); 1"))
print(pari("my(Q=9, g=ffprimroot(ffgen(Q,'a)), x=g^0); for(k=1,Q-1, my(vv=Vec(lift(x.pol))); print(k, \"  \", x, \"  \", vv, \"  \", sum(j=1,#vv,vv[j]*Q^(j-1))); x=x*g); 1"))
