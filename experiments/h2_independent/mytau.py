# Independent E, tau, N. Nothing imported from the programs under test; only coef.json (trial coefficients) is read.
# prolate x=cosh mu, y=cos nu ; phi average of t^k by elliptic K,E + Legendre-function recurrence ; 4D Gauss with corner maps
import json, sys, time
import numpy as np
from scipy.special import ellipkm1, ellipe
def basis():
    B = []
    for d in range(7):
        for n in range(min(2, d)+1):
            for m in range(0, d-n+1, 2):
                for j in range(m+1):
                    for i in range(d-n-m+1):
                        k, l = d-n-m-i, m-j
                        if (i, j) < (k, l): continue
                        B.append((i, j, k, l, n))
    return B
def tensor(c):
    T = np.zeros((3, 7, 7, 7, 7))      # n, i,k, j,l   in powers of (x-1),(z-1),y,w
    B = basis(); assert len(B) == len(c) == 118
    for (i, j, k, l, n), v in zip(B, c):
        v = v/2**55
        T[n, i, k, j, l] += v
        if (i, j) != (k, l): T[n, k, i, l, j] += v
    return T
def der(T, ax):
    k = np.arange(7).reshape([-1 if a == ax else 1 for a in range(5)])
    return np.roll(T*k, -1, axis=ax)
def g01(n):
    a, w = np.polynomial.legendre.leggauss(n); return (a+1)/2, w/2
def run(R, c, n, M=4.35, pr=3, chunk=4, Eref=None):
    h = R/2; T0 = tensor(c); i, k, j, l = 1, 2, 3, 4
    Tx = der(T0, i)-T0; Txx = der(Tx, i)-Tx; Tz = der(T0, k)-T0; Tzz = der(Tz, k)-Tz
    Ty = der(T0, j); Tyy = der(Ty, j); Tw = der(T0, l); Tww = der(Tw, l)
    Ts = [t.reshape(3, 49, 49) for t in (T0, Tx, Txx, Ty, Tyy, Tz, Tzz, Tw, Tww)]
    g, gw = g01(n)
    r, rw = g**pr, gw*pr*g**(pr-1)                     # radial, power map for the log at the corner
    s, sw = g*g, 2*g*gw                               # Duffy angle, zero end
    e2, e2w = g*g*(3-2*g), 6*g*(1-g)*gw               # both ends
    tot = np.zeros(4)
    for tri in (0, 1):
        for lo in range(0, n, chunk):
            rr, rrw = r[lo:lo+chunk, None], rw[lo:lo+chunk, None]
            xi = (rr*np.ones_like(s) if tri == 0 else rr*s).ravel(); et = (rr*s if tri == 0 else rr*np.ones_like(s)).ravel()
            W = (rrw*rr*sw).ravel()*M*np.pi
            p, q = xi*M, et*np.pi
            m1 = (M-p)[:, None]*g**2; wa = (M-p)[:, None]*2*g*gw; m2 = m1+p[:, None]
            n1 = (np.pi-q)[:, None]*e2; wn = (np.pi-q)[:, None]*e2w; n2 = n1+q[:, None]
            X = 2*np.sinh(m1/2)**2; Z = 2*np.sinh(m2/2)**2; Y = np.cos(n1); V = np.cos(n2)
            pw = np.arange(7)
            A = ((X[..., None]**pw)[..., :, None]*(Z[..., None]**pw)[..., None, :]).reshape(*X.shape, 49)
            A = A*np.exp(-(X+Z))[..., None]
            Bm = ((Y[..., None]**pw)[..., :, None]*(V[..., None]**pw)[..., None, :]).reshape(*Y.shape, 49).transpose(0, 2, 1)
            P, Px, Pxx, Py, Pyy, Pz, Pzz, Pw, Pww = [[(A@t[a])@Bm for a in range(3)] for t in Ts]
            sh1, sh2 = np.sinh(m1)[..., None], np.sinh(m2)[..., None]; sn1, sn2 = np.sin(n1)[:, None, :], np.sin(n2)[:, None, :]
            x, z = 1+X[..., None], 1+Z[..., None]; y, v = Y[:, None, :], V[:, None, :]
            D, D2 = sh1**2+sn1**2, sh2**2+sn2**2
            rA, rB, sA, sB = x+y, x-y, z+v, z-v
            # accurate small distances to the foci
            rA = 2*np.sinh(m1/2)[..., None]**2+2*np.cos(n1/2)[:, None, :]**2; rB = 2*np.sinh(m1/2)[..., None]**2+2*np.sin(n1/2)[:, None, :]**2
            sA = 2*np.sinh(m2/2)[..., None]**2+2*np.cos(n2/2)[:, None, :]**2; sB = 2*np.sinh(m2/2)[..., None]**2+2*np.sin(n2/2)[:, None, :]**2
            wt = (W[:, None]*wa)[..., None]*wn[:, None, :]*sh1*sh2*sn1*sn2*D*D2
            f = lambda a: np.sinh(a)**2
            Sm, Dm = f((m1+m2)/2)[..., None], f(p/2)[:, None, None]
            Sn, Dn = (np.sin((n1+n2)/2)**2)[:, None, :], (np.sin(q/2)**2)[:, None, None]
            tmin2 = 4*(Sm+Sn)*(Dm+Dn); tmax2 = 4*(Sm+Dn)*(Dm+Sn)
            ratio = tmin2/tmax2; tm = np.sqrt(tmax2)
            ratio = np.minimum(ratio, 1.0)
            av = {-1: 2/np.pi*ellipkm1(ratio)/tm, 0: 1.0, 1: 2/np.pi*ellipe(1-ratio)*tm}
            a_, c2 = (tmin2+tmax2)/2, tmin2*tmax2
            av[2] = a_
            for kk in range(1, 5):
                nu = kk/2; av[kk+2] = ((2*nu+1)*a_*av[kk]-nu*c2*av[kk-2])/(nu+1)
            # Laplacians, coefficients of t^-1..t^2
            rho = [0, 0, 0, 0]
            def add(k, v): rho[k+1] = rho[k+1]+v
            U = 1/(2*h)-(1/rA+1/rB+1/sA+1/sB)/h
            for (x_, y_, D_, a1, b1, a2, b2, F1, F11, G1, G11, s1, c1) in (
                (x, y, D, rA, rB, sA, sB, Px, Pxx, Py, Pyy, sh1, sn1), (z, v, D2, sA, sB, rA, rB, Pz, Pzz, Pw, Pww, sh2, sn2)):
                cA, cB = (a1-a2)*(a1+a2)/(2*a1), (b1-b2)*(b1+b2)/(2*b1)
                xt0, yt0 = (cA+cB)/2, (cA-cB)/2                 # grad x . grad t = xt0/t + xt1 t
                xt1, yt1 = (1/a1+1/b1)/4, (1/a1-1/b1)/4
                for a in range(3):
                    lap = (s1**2*F11[a]+2*x_*F1[a]+c1**2*G11[a]-2*y_*G1[a])/D_
                    add(a, -lap/(2*h*h))
                    if a:
                        add(a-2, -a*(F1[a]*xt0+G1[a]*yt0)/(h*h))     # 2*(1/2)*a t^(a-1)*(xt0/t)
                        add(a, -a*(F1[a]*xt1+G1[a]*yt1)/(h*h))
                        add(a-2, -a*(a+1)*P[a]/(2*h*h))              # t^a: a(a-1)+2a
            for a in range(3):
                add(a, (U-Eref)*P[a])
                add(a-1, P[a]/h)
            def quad(u, w, su, sw_, extra):
                r_ = 0
                for ia, u_ in enumerate(u):
                    for ib, w_ in enumerate(w):
                        r_ = r_+(wt*u_*w_*av[ia+su+ib+sw_+extra]).sum()
                return r_
            tot += [quad(P, P, 0, 0, 0), quad(P, rho, 0, -1, 0), quad(P, rho, 0, -1, 1), 0]
            tot[3] += quad(rho, rho, -1, -1, 1)
            tau2 = quad(P, P, 0, 0, 1); run.pp += tau2
    # measure: x<=z, nu1<=nu2 is one quarter; dy/2 dw/2
    N, d, pr1, rr1 = tot; dE = d/N
    return N, Eref+dE, h*(rr1-2*dE*pr1+dE*dE*run.pp)/N
if __name__ == '__main__':
    key = sys.argv[1]; C = json.load(open('coef.json'))[key]
    for n in map(int, sys.argv[2:]):
        for pr in (2, 3):
            t = time.time(); run.pp = 0.0
            print(key, n, pr, *('%.15g' % q for q in run(int(key)/1000, C, n, pr=pr, Eref={'1400': -1.17447395, '1375': -1.17434452, '1450': -1.17405521, '2400': -1.10241125}[key])), round(time.time()-t, 1), flush=True)
