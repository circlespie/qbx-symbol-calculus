"""Target-side schemes (QBX, hedgehog) for 2D layer potentials on smooth closed curves.
Trigonometric (periodic trapezoid) Nystrom discretization, N even.
Coefficient / check-point integrals: trapezoid on an os-times oversampled grid,
density trig-interpolated (band-limited), so quadrature error is exponentially small.

Conventions (Laplace): G(x,y) = -(1/2pi) log|x-y|, n outward.
  S[tau](x) = int G tau ds,  D[tau](x) = int dG/dn_y tau ds,  N = d/dn_x D.
  For real tau, D[tau](z) = -Re C[tau](z), C = Cauchy integral (1/2 pi i) int tau/(zeta-z) dzeta.
  On the unit circle: S(m)=1/(2|m|), D_+(m)=+1/2, D_-(m)=-1/2 (m != 0), D_-(0)=-1, D_+(0)=0, N(m)=-|m|/2.
"""
import numpy as np
from scipy.special import hankel1, jv, comb
from scipy import stats

# ---------------------------------------------------------------- geometry
def circle(N, R=1.0):
    t = 2*np.pi*np.arange(N)/N
    z = R*np.exp(1j*t); dz = 1j*R*np.exp(1j*t)
    return t, z, dz

def kite(N):
    t = 2*np.pi*np.arange(N)/N
    z = (np.cos(t) + 0.65*np.cos(2*t) - 0.65) + 1j*1.5*np.sin(t)
    dz = (-np.sin(t) - 1.3*np.sin(2*t)) + 1j*1.5*np.cos(t)
    return t, z, dz

def geom(name, N):
    return circle(N) if name == "circle" else kite(N)

def normal(dz):
    return -1j*dz/np.abs(dz)          # outward for CCW curves

# ---------------------------------------------------------------- trig interpolation N -> M
def interp_matrix(N, M):
    """M x N real matrix: values at N equispaced nodes -> trig interpolant at M nodes (N even, Nyquist split)."""
    I = np.eye(N)
    V = np.fft.fft(I, axis=0)/N
    Vf = np.zeros((M, N), complex)
    h = N//2
    Vf[:h] = V[:h]
    Vf[M-h+1:] = V[h+1:]
    Vf[h] += 0.5*V[h]; Vf[M-h] += 0.5*V[h]
    return np.real(np.fft.ifft(Vf, axis=0)*M)

def spectral_derivative(N):
    k = np.fft.fftfreq(N, 1.0/N); k[N//2] = 0.0
    F = np.fft.fft(np.eye(N), axis=0)
    return np.real(np.fft.ifft(1j*k[:, None]*F, axis=0))

# ---------------------------------------------------------------- QBX (Laplace)
def qbx_laplace(name, N, r, p, side, os=8, ops=("D",)):
    """One-sided Laplace QBX matrices (N x N real). side=+1 exterior centers, -1 interior.
    r: scalar or length-N array of center distances. Returns dict of requested ops among D,S,N."""
    t, z, dz = geom(name, N)
    M = os*N
    tf, zf, dzf = geom(name, M)
    P = interp_matrix(N, M)
    n = normal(dz)
    r = np.broadcast_to(np.asarray(r, float), (N,))
    c = z + side*r*n
    out = {o: np.zeros((N, M)) for o in ops}
    dt = 2*np.pi/M
    for i in range(N):
        d = zf - c[i]; u = z[i] - c[i]; q = u/d
        if "D" in ops or "N" in ops:
            base = dzf*dt/(2j*np.pi)       # C^Q(x) = sum_k base_k tau_k sum_{l<=p} u^l d^{-(l+1)}
            if "D" in ops:
                g = np.zeros(M, complex); ql = np.ones(M, complex)
                for l in range(p+1):
                    g += ql; ql = ql*q
                out["D"][i] = -np.real(base*g/d)
            if "N" in ops:
                g = np.zeros(M, complex)
                for l in range(1, p+1):
                    g += l*u**(l-1)/d**(l+1)
                out["N"][i] = -np.real(n[i]*base*g)
        if "S" in ops:
            s = np.zeros(M, complex); ql = np.ones(M, complex)
            for l in range(1, p+1):
                ql = ql*q; s += ql/l
            out["S"][i] = -(1/(2*np.pi))*np.abs(dzf)*dt*(np.log(np.abs(c[i]-zf)) - np.real(s))
    return {o: out[o] @ P for o in ops}

# ---------------------------------------------------------------- hedgehog (Laplace D)
def hedgehog_laplace_D(name, N, r, P_ord, side, os=8):
    """Check points at t_j=(j+1) r, j=0..P, along side*n; Lagrange extrapolation to t=0.
    Extrapolation weights L_j(0) = (-1)^j C(P+1, j+1)."""
    t, z, dz = geom(name, N)
    M = os*N
    tf, zf, dzf = geom(name, M)
    Pm = interp_matrix(N, M)
    n = normal(dz)
    dt = 2*np.pi/M
    L = np.array([(-1)**j*comb(P_ord+1, j+1, exact=True) for j in range(P_ord+1)], float)
    A = np.zeros((N, M))
    base = dzf*dt/(2j*np.pi)
    for i in range(N):
        for j in range(P_ord+1):
            y = z[i] + side*(j+1)*r*n[i]
            A[i] += L[j]*(-np.real(base/(zf - y)))
    return A @ Pm

# ---------------------------------------------------------------- Kress (Laplace S), Maue N
def kress_laplace_S(name, N):
    t, z, dz = geom(name, N)
    n2 = N//2
    sp = np.abs(dz)
    T = t[:, None] - t[None, :]
    R = - (np.pi/n2**2)*np.cos(n2*T)
    for m in range(1, n2):
        R -= (2*np.pi/n2)*np.cos(m*T)/m
    with np.errstate(divide="ignore", invalid="ignore"):
        L2 = np.log(np.abs(z[:, None]-z[None, :])) - 0.5*np.log(4*np.sin(T/2)**2)
    L2[np.diag_indices(N)] = np.log(sp)
    return -(1/(2*np.pi))*(0.5*R + (np.pi/n2)*L2)*sp[None, :]

def maue_N(name, N, S):
    t, z, dz = geom(name, N)
    Ds = spectral_derivative(N)/np.abs(dz)[:, None]
    return Ds @ S @ Ds

# ---------------------------------------------------------------- QBX (Helmholtz, circle/kite, trapezoid)
def qbx_helmholtz(name, N, k, r, p, side, os=8):
    t, z, dz = geom(name, N)
    M = os*N
    tf, zf, dzf = geom(name, M)
    P = interp_matrix(N, M)
    n = normal(dz); nf = normal(dzf)
    wf = np.abs(dzf)*2*np.pi/M
    c = z + side*r*n
    Ls = np.arange(-p, p+1); Lx = np.arange(-p-1, p+2)
    S = np.zeros((N, M), complex); D = np.zeros((N, M), complex)
    for i in range(N):
        d = zf - c[i]; rho = np.abs(d); th = np.angle(d)
        Hx = hankel1(Lx[:, None], k*rho[None, :]); H = Hx[1:-1]; dH = 0.5*(Hx[:-2]-Hx[2:])
        e = np.exp(-1j*Ls[:, None]*th[None, :])
        rhat = d/rho; that = 1j*rhat
        ndr = np.real(np.conj(nf)*rhat); ndt = np.real(np.conj(nf)*that)
        dn = (k*dH*ndr[None, :] - 1j*Ls[:, None]*H*ndt[None, :]/rho[None, :])*e
        u = z[i] - c[i]
        tf_ = jv(Ls, k*np.abs(u))*np.exp(1j*Ls*np.angle(u))
        S[i] = 0.25j*(tf_ @ (H*e))*wf
        D[i] = 0.25j*(tf_ @ dn)*wf
    return S @ P, D @ P

# ---------------------------------------------------------------- symbols
def F_qbx_ext(m, r, p):
    m = np.abs(np.asarray(m)); s = r/(1+r)
    return np.where(m == 0, 1.0, stats.nbinom.cdf(p, np.maximum(m, 1), 1-s))

def F_qbx_int(m, r, p):
    m = np.abs(np.asarray(m))
    return stats.binom.cdf(p, m, r)

def F_qbxN_ext(m, r, p):  # derivative of order-p expansion: NB(|m|+1, s) at p-1
    m = np.abs(np.asarray(m)); s = r/(1+r)
    return stats.nbinom.cdf(p-1, m+1, 1-s)

def F_qbxN_int(m, r, p):  # Bin(|m|-1, r) at p-1
    m = np.abs(np.asarray(m))
    return stats.binom.cdf(p-1, np.maximum(m-1, 0), r)

def phi_qbx(lam, p):
    return stats.poisson.cdf(p, lam)

def phi_hh(lam, P):
    return 1 - (1 - np.exp(-lam))**(P+1)

def F_hh_ext(m, r, P):
    m = np.abs(np.asarray(m, float))
    return sum((-1)**j*comb(P+1, j+1)*(1+(j+1)*r)**(-m) for j in range(P+1))

def F_hh_int(m, r, P):
    m = np.abs(np.asarray(m, float))
    return sum((-1)**j*comb(P+1, j+1)*(1-(j+1)*r)**(m) for j in range(P+1))

def F_qbx_helm_ext(m, k, r, p):
    m = np.asarray(m)
    out = []
    for mm in np.atleast_1d(m):
        Ls = np.arange(-p, p+1)
        out.append(np.sum(hankel1(mm+Ls, k*(1+r))*jv(Ls, k*r))/hankel1(mm, k))
    return np.array(out)

def G_qbx_helm_int(m, k, r, p):   # truncated value of J_m(k)
    out = []
    for mm in np.atleast_1d(m):
        Ls = np.arange(-p, p+1)
        out.append(np.sum((-1.0)**Ls*jv(mm+Ls, k*(1-r))*jv(Ls, k*r)))
    return np.array(out)

# ---------------------------------------------------------------- spectra on the circle
def circle_symbols_of(A):
    """For a circulant-structured N x N matrix A on equispaced circle nodes, return (m, lambda_m, offdiag)
    where lambda_m = Rayleigh quotient on e^{i m t}, and offdiag = max relative residual ||A v - lam v||/||v||."""
    N = A.shape[0]
    t = 2*np.pi*np.arange(N)/N
    ms = np.fft.fftfreq(N, 1.0/N).astype(int)
    lam = np.zeros(N, complex); res = np.zeros(N)
    for idx, m in enumerate(ms):
        v = np.exp(1j*m*t)
        Av = A @ v
        lam[idx] = np.vdot(v, Av)/N
        res[idx] = np.linalg.norm(Av - lam[idx]*v)/np.sqrt(N)
    return ms, lam, res

# ---------------------------------------------------------------- GMRES with exact residual history
def gmres_hist(A, b, kmax, tol=1e-15):
    n = len(b)
    beta = np.linalg.norm(b)
    Q = np.zeros((n, kmax+1), complex); H = np.zeros((kmax+1, kmax), complex)
    Q[:, 0] = b/beta
    hist = [1.0]
    for k in range(kmax):
        w = A @ Q[:, k]
        for j in range(k+1):
            H[j, k] = np.vdot(Q[:, j], w); w = w - H[j, k]*Q[:, j]
        for j in range(k+1):          # reorthogonalize
            hh = np.vdot(Q[:, j], w); H[j, k] += hh; w = w - hh*Q[:, j]
        H[k+1, k] = np.linalg.norm(w)
        e1 = np.zeros(k+2, complex); e1[0] = beta
        y, *_ = np.linalg.lstsq(H[:k+2, :k+1], e1, rcond=None)
        res = np.linalg.norm(e1 - H[:k+2, :k+1] @ y)/beta
        hist.append(res)
        if res < tol or H[k+1, k] < 1e-300:
            break
        Q[:, k+1] = w/H[k+1, k]
    return np.array(hist)

from scipy.special import logsumexp
def logF_qbx_ext(m, r, p):
    m = np.atleast_1d(np.abs(m)); s = r/(1+r)
    L = np.array([stats.nbinom.logpmf(l, m, 1-s) for l in range(p+1)])
    return logsumexp(L, axis=0)

def logF_qbx_int(m, r, p):
    m = np.atleast_1d(np.abs(m))
    L = np.array([stats.binom.logpmf(l, m, r) for l in range(p+1)])
    return logsumexp(L, axis=0)
