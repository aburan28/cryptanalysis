from sage.libs.pari import pari
pari.allocatemem(1<<28)
s2 = "f(e)={my(z=ffgen(3,'a)); subst(Pol(digits(e,3)), a, z)}\nT=[1,2,0]; U=[2,0,1]; vector(#T, k, [subst(lift((f(T[k])*f(U[k])).pol), a, 3), subst(lift((f(T[k])+f(U[k])).pol), a, 3), if(T[k]==0, 0, subst(lift((f(T[k])^-1).pol), a, 3))])"
r = pari(s2); print("type", r.type(), r)
print([row.python_list_small() for row in r])
