# r* and the far bound with an own small variational ion function (plain floats, own matrix elements by quadrature)
import numpy as np
from scipy.linalg import eigh
lit = {}
for R in (2.8, 3.5, 4.25, 5.25, 6.5):
    h = R/2
    a, wa = np.polynomial.laguerre.laggauss(60); yq, wy = np.polynomial.legendre.leggauss(60)
    res = []
    for par in (0, 1):
        b = {0: 1.0, 1: 1.0}[par]*h*1.3+.3
        X = 1+a/(2*b); wx = wa/(2*b)
        nx, ny = 12, 9
        L = np.array([np.polynomial.laguerre.lagval(a, np.eye(nx)[i]) for i in range(nx)])
        dL = np.array([2*b*np.polynomial.laguerre.lagval(a, np.polynomial.laguerre.lagder(np.eye(nx)[i])) if i else 0*a for i in range(nx)])-b*L
        J = [2*j+par for j in range(ny)]
        P = np.array([np.polynomial.legendre.legval(yq, np.eye(40)[j]) for j in J]); dP = np.array([np.polynomial.legendre.legval(yq, np.polynomial.legendre.legder(np.eye(40)[j])) if j else 0*yq for j in J])
        gx = lambda f, A=L, B=L: (A*wx*f)@B.T
        gy = lambda f, A=P, B=P: (A*wy*f)@B.T
        N = np.kron(gx(X**2), gy(1+0*yq))-np.kron(gx(1+0*X), gy(yq**2))
        H = (np.kron(gx(X**2-1, dL, dL), gy(1+0*yq))+np.kron(gx(1+0*X), gy(1-yq**2, dP, dP)))/(2*h*h)-np.kron(gx(2*X), gy(1+0*yq))/h
        e, c = eigh(H, N); c = c[:, 0]
        r2 = h*h*(c@(np.kron(gx(X**4), gy(1+0*yq))-np.kron(gx(1+0*X), gy(yq**4)))@c-1)
        res.append((e[0], r2))
    (g, r2), (o, _) = res
    rs = np.sqrt(2*r2); v0 = min(g-.5, 2*o)-2*g
    print(R, 'g %.12f o %.12f r* %.9f v0 %.6f 1/r* %.6f bound %.12f' % (g, o, rs, v0, 1/rs, 2*g+1/R+min(v0, 1/rs)))
