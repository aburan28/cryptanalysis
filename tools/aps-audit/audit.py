import csv
import hashlib
from pathlib import Path
import numpy as np

assert hashlib.sha256(Path('table2.csv').read_bytes()).hexdigest() == 'a43d277d1a5b1d314638d060f313971849bfb371f4c8ce59c2d68c1e474c265a'
data = np.loadtxt('table2.csv', delimiter=',', skiprows=1)
x = data[:,0]
Y = np.log2(data[:,2::2].T)
z = x-x.mean()
knots = np.arange(14,20)
hinges = np.maximum(x[:,None]-knots,0)
rng = np.random.default_rng(20261214)
N = 100000

def holm(p):
    order = np.argsort(p)
    out = np.empty_like(p)
    out[order] = np.minimum(1, np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    return out

def score(y, degree):
    # Orthogonal projection removes the entire null trend, including intercept.
    X = np.vander(z,degree+1)
    Q = np.linalg.qr(X)[0]
    P = np.eye(len(z))-Q@Q.T
    H = P @ hinges
    H /= np.linalg.norm(H,axis=0)
    residual = y @ P
    return (residual@H)**2 / np.sum(residual**2,axis=1,keepdims=True)

def rss(X,y):
    diff = y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    return diff@diff

# Check the projection formula against direct fits for every observed case.
for degree in [1,2]:
    X = np.vander(z,degree+1)
    direct = [[1-rss(np.column_stack((X,h)),y)/rss(X,y) for h in hinges.T] for y in Y]
    np.testing.assert_allclose(score(Y,degree),direct)
np.testing.assert_allclose(holm(np.array([.04,.001,.03])),[.06,.003,.06])
with open('tests.csv','w') as f:
    writer = csv.writer(f, lineterminator='\n')
    writer.writerow(['noise','baseline','m','best_knot','fraction_removed','exceedances','p_mc','p_holm'])
    for noise in ['normal','t4','doubling_sd','ar1']:
        E = rng.standard_t(4,(N,12)) if noise=='t4' else rng.normal(size=(N,12))
        if noise=='doubling_sd':
            E *= np.linspace(1,2,12)
        if noise=='ar1':
            E = E @ np.linalg.cholesky(.5**np.abs(x[:,None]-x)).T
        results = []
        for d in [1,2]:
            null = score(E,d).max(axis=1)
            for m,row in enumerate(score(Y,d),3):
                count = int(np.sum(null>=row.max()))
                results.append([noise,d,m,knots[row.argmax()],row.max(),count,(count+1)/(N+1)])
        for row,p in zip(results,holm(np.array([r[-1] for r in results]))):
            writer.writerow(row+[p])
            print(*row[:4],round(row[4],3),row[5],round(p,5))

def forecast(y,i,model):
    candidates = [None] if model in ('linear','quadratic') else [k for k in knots if k<=x[i-3]]
    fits = []
    for k in candidates:
        X = np.vander(z,3 if model=='quadratic' else 2)
        if k is not None:
            h = np.maximum(x-k,0) if model=='hinge' else .5*np.logaddexp(0,2*(x-k))
            X = np.column_stack((X,h))
        beta = np.linalg.lstsq(X[:i],y[:i],rcond=None)[0]
        fits.append((rss(X[:i],y[:i]),k,X[i]@beta))
    return min(fits)

with open('forecasts.csv','w') as f:
    writer = csv.writer(f, lineterminator='\n')
    writer.writerow(['m','model','bit','knot','predicted_log2','actual_log2','absolute_error_log2'])
    for m,y in enumerate(Y,3):
        for model in ['linear','quadratic','hinge','smooth']:
            errors = []
            for i in range(8,12):
                _,k,pred = forecast(y,i,model)
                errors.append(abs(pred-y[i]))
                writer.writerow([m,model,int(x[i]),k,pred,y[i],errors[-1]])
            print(m,model,round(np.mean(errors),4),round(2**np.mean(errors),4))
