"""
Finite-difference pricer for the Black-Scholes PDE.

European call: explicit, fully implicit and Crank-Nicolson schemes compared with the
closed-form price (convergence and stability). American put: Crank-Nicolson with
projected SOR, checked against a binomial tree.

Run:  python pde_pricer.py
Writes results.json and two figures.
"""
import json
import numpy as np
from math import log, sqrt, exp
from scipy.stats import norm
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

K, r, sigma, T = 100.0, 0.03, 0.20, 1.0
S0 = 100.0
Smax = 4 * K


def bs_call(S, K, r, sig, T):
    d1 = (log(S / K) + (r + 0.5 * sig**2) * T) / (sig * sqrt(T))
    return S * norm.cdf(d1) - K * exp(-r * T) * norm.cdf(d1 - sig * sqrt(T))


def grid(M, N):
    S = np.linspace(0, Smax, M + 1)
    return S, T / N


def tridiag_coeffs(S, dt):
    """Coefficients of the spatial operator L V = 0.5 s^2 S^2 V_SS + r S V_S - r V on interior nodes."""
    i = np.arange(1, len(S) - 1)
    a = 0.5 * sigma**2 * i**2 - 0.5 * r * i      # coefficient of V_{i-1}
    b = -sigma**2 * i**2 - r                     # coefficient of V_i
    c = 0.5 * sigma**2 * i**2 + 0.5 * r * i      # coefficient of V_{i+1}
    return a, b, c


def european_call(M, N, scheme):
    S, dt = grid(M, N)
    V = np.maximum(S - K, 0.0)
    a, b, c = tridiag_coeffs(S, dt)
    for n in range(N):
        tau = (n + 1) * dt                       # time to maturity after this step
        up_new = Smax - K * exp(-r * tau)
        inner = V[1:-1]
        if scheme == "explicit":
            Vn = inner + dt * (a * V[:-2] + b * inner + c * V[2:])
            V[1:-1] = Vn
        else:
            theta = 1.0 if scheme == "implicit" else 0.5
            rhs = inner + (1 - theta) * dt * (a * V[:-2] + b * inner + c * V[2:])
            # boundary contribution at the new time level (V[0] = 0)
            rhs[-1] += theta * dt * c[-1] * up_new
            ab = np.zeros((3, M - 1))
            ab[0, 1:] = -theta * dt * c[:-1]
            ab[1, :] = 1 - theta * dt * b
            ab[2, :-1] = -theta * dt * a[1:]
            V[1:-1] = solve_banded((1, 1), ab, rhs)
        V[0] = 0.0
        V[-1] = up_new
    return S, V


def price_at(S, V, s0):
    return float(np.interp(s0, S, V))


def american_put(M, N, omega=1.3, tol=1e-9):
    S, dt = grid(M, N)
    payoff = np.maximum(K - S, 0.0)
    V = payoff.copy()
    a, b, c = tridiag_coeffs(S, dt)
    th = 0.5
    for n in range(N):
        rhs = V[1:-1] + (1 - th) * dt * (a * V[:-2] + b * V[1:-1] + c * V[2:])
        Vn = V.copy()
        Vn[0] = K                                 # deep in the money: exercise immediately
        Vn[-1] = 0.0
        rhs[0] += th * dt * a[0] * Vn[0]
        for _ in range(10000):                    # projected SOR
            err = 0.0
            for j in range(1, M):
                k = j - 1
                lo = Vn[j - 1]
                hi = Vn[j + 1]
                y = (rhs[k] + th * dt * (a[k] * lo + c[k] * hi)) / (1 - th * dt * b[k])
                y = Vn[j] + omega * (y - Vn[j])
                y = max(y, payoff[j])
                err = max(err, abs(y - Vn[j]))
                Vn[j] = y
            if err < tol:
                break
        V = Vn
    return S, V


def binomial_american_put(n):
    dt = T / n
    u = exp(sigma * sqrt(dt)); d = 1 / u
    p = (exp(r * dt) - d) / (u - d)
    j = np.arange(n + 1)
    ST = S0 * u ** (n - j) * d ** j
    V = np.maximum(K - ST, 0.0)
    for i in range(n - 1, -1, -1):
        j = np.arange(i + 1)
        Si = S0 * u ** (i - j) * d ** j
        V = np.maximum(np.exp(-r * dt) * (p * V[:-1] + (1 - p) * V[1:]), K - Si)
    return float(V[0])


OUT = {}
exact = bs_call(S0, K, r, sigma, T)
OUT["bs_call"] = exact

# ---------------------------------------------------------------- convergence of the three schemes
Ms = [25, 50, 100, 200, 400]
errs = {"implicit": [], "crank_nicolson": []}
for M in Ms:
    N = M                                         # refine space and time together
    for name, scheme in (("implicit", "implicit"), ("crank_nicolson", "cn")):
        S, V = european_call(M, N, scheme)
        errs[name].append(abs(price_at(S, V, S0) - exact))
slopes = {k: float(np.polyfit(np.log(Ms), np.log(v), 1)[0]) for k, v in errs.items()}
OUT["convergence"] = {"M": Ms, "abs_error": errs, "loglog_slope": slopes}

# ---------------------------------------------------------------- stability of the explicit scheme
M = 100
stab = {}
for N in (100, 200, 400, 2000):
    S, V = european_call(M, N, "explicit")
    val = price_at(S, V, S0)
    stab[N] = {"dt_over_limit": float((T / N) / (1.0 / (sigma**2 * M**2))),
               "max_abs_value_on_grid": float(np.max(np.abs(V))),
               "price": float(val) if np.isfinite(val) else None}
OUT["explicit_stability"] = stab

# ---------------------------------------------------------------- American put
Mp, Np = 200, 200
S, Vp = american_put(Mp, Np)
OUT["american_put"] = {"pde": price_at(S, Vp, S0), "binomial_2000": binomial_american_put(2000)}

# ---------------------------------------------------------------- figures
fig, ax = plt.subplots(figsize=(6, 4))
for k, v in errs.items():
    ax.loglog(Ms, v, "o-", label=f"{k.replace('_', ' ')} (slope {slopes[k]:.2f})")
ax.set_xlabel("grid points M (N = M time steps)"); ax.set_ylabel("absolute error at S0")
ax.set_title("European call: finite-difference error"); ax.legend(); ax.grid(True, which="both", alpha=0.3)
fig.tight_layout(); fig.savefig("fig1_convergence.png", dpi=170); plt.close(fig)

fig, ax = plt.subplots(figsize=(6, 4))
mask = (S > 50) & (S < 150)
ax.plot(S[mask], Vp[mask], label="American put (PDE)")
ax.plot(S[mask], np.maximum(K - S[mask], 0), "--", label="payoff")
ax.set_xlabel("S"); ax.set_ylabel("value today"); ax.legend(); ax.grid(True, alpha=0.3)
ax.set_title("American put and early-exercise region")
fig.tight_layout(); fig.savefig("fig2_american_put.png", dpi=170); plt.close(fig)

json.dump(OUT, open("results.json", "w"), indent=1)
print(json.dumps(OUT, indent=1))
