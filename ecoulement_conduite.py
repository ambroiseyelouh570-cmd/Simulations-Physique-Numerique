"""
============================================================
 PROJET 2 (version Python) : Poiseuille et Colebrook-White
 ----------------------------------------------------------
 Auteur : Fafadji Ambroise YELOUH  |  Février 2025, revu décembre 2026
 Même calcul que ecoulement_conduite_poiseuille.m (MATLAB),
 réécrit en Python pour comparer les deux langages.
============================================================
"""
import numpy as np

# ----------------------------------------------------------
# 1) Profil de Poiseuille par différences finies (12 nœuds)
#    (mu/r) d/dr(r dv/dr) = -G, dv/dr(0) = 0, v(R) = 0
# ----------------------------------------------------------
R, mu, G = 0.05, 1.0e-3, 0.005
N = 11
h = R / N
r = np.arange(N + 1) * h
A = np.zeros((N + 1, N + 1))
b = np.full(N + 1, -G / mu)
A[0, 0], A[0, 1] = -4 / h**2, 4 / h**2              # axe : symétrie
for i in range(1, N):
    rp, rm = r[i] + h / 2, r[i] - h / 2
    A[i, i - 1] = rm / (r[i] * h**2)
    A[i, i] = -(rp + rm) / (r[i] * h**2)
    A[i, i + 1] = rp / (r[i] * h**2)
A[N, N], b[N] = 1.0, 0.0                              # paroi : v(R) = 0
v_num = np.linalg.solve(A, b)
v_exact = G / (4 * mu) * (R**2 - r**2)
print(f"Poiseuille : écart max relatif = {np.max(np.abs(v_num - v_exact)) / v_exact.max():.1e}")

# ----------------------------------------------------------
# 2) Colebrook-White par Newton-Raphson sur x = 1/sqrt(f)
# ----------------------------------------------------------
def colebrook_newton(Re, epsD, f0=0.02, tol=1e-15, verbose=False):
    F = lambda x: x + 2 * np.log10(epsD / 3.7 + 2.51 * x / Re)
    dF = lambda x: 1 + (2 / np.log(10)) * (2.51 / Re) / (epsD / 3.7 + 2.51 * x / Re)
    x = 1 / np.sqrt(f0)
    if verbose:
        print(f"   départ      : résidu = {abs(F(x)):.1e}")
    for it in range(1, 51):
        x -= F(x) / dF(x)
        if verbose:
            print(f"   itération {it} : f = {1 / x**2:.6f}, résidu = {abs(F(x)):.1e}")
        if abs(F(x)) < tol:
            break
    return 1 / x**2

print("Colebrook, Re = 1e5, epsilon/D = 1e-4 :")
f = colebrook_newton(1e5, 1e-4, verbose=True)
print(f"   f = {f:.4f}")
