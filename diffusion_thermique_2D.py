"""
============================================================
 PROJET 3a : Équation de la chaleur 2D par différences finies
 ----------------------------------------------------------
 Auteur : Fafadji Ambroise YELOUH  |  Novembre 2025, revu décembre 2026
 Outil  : Python (NumPy, SciPy, Matplotlib)
 ----------------------------------------------------------
   dT/dt = alpha (d2T/dx2 + d2T/dy2) sur une plaque carrée,
   bords maintenus à température nulle (Dirichlet).
   Unités réduites : alpha = 1, côté de la plaque = 1.

 Schémas comparés :
   - Euler explicite : stable seulement si r = alpha dt / h^2 <= 1/4
   - Crank-Nicolson  : inconditionnellement stable ; la matrice
     est factorisée une seule fois (LU creuse) puis réutilisée

 Étapes :
   1) Validation sur une solution exacte (mode sin(pi x) sin(pi y))
   2) Démonstration de la limite de stabilité (r = 0,24 / 0,26 / CN r = 2)
   3) Évolution de deux sources chaudes (disque + tache gaussienne)
============================================================
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import diags, identity, kron
from scipy.sparse.linalg import splu

# ----------------------------------------------------------
# Grille : N x N points intérieurs, bords à T = 0
# ----------------------------------------------------------
N = 60                      # 60 x 60 = 3 600 inconnues
h = 1.0 / (N + 1)           # pas d'espace
alpha = 1.0                 # diffusivité (unités réduites)
x = np.linspace(h, 1 - h, N)
X, Y = np.meshgrid(x, x)
os.makedirs("figures", exist_ok=True)


def laplacien_2d(N, h):
    """Laplacien 5 points sur la grille intérieure, en matrice creuse (N^2 x N^2)."""
    d1 = diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(N, N)) / h**2   # dérivée seconde 1D
    I = identity(N)
    return (kron(I, d1) + kron(d1, I)).tocsc()


LAP = laplacien_2d(N, h)


def pas_explicite(T, r):
    """Un pas d'Euler explicite : T <- T + r h^2 * Laplacien(T)."""
    return T + r * h**2 * (LAP @ T)


def solveur_crank_nicolson(r):
    """Prépare Crank-Nicolson : (I - dt/2 A) T^{n+1} = (I + dt/2 A) T^n."""
    dt = r * h**2 / alpha
    I = identity(N * N, format="csc")
    gauche = splu((I - 0.5 * alpha * dt * LAP).tocsc())    # factorisée une seule fois
    droite = (I + 0.5 * alpha * dt * LAP).tocsr()
    return lambda T: gauche.solve(droite @ T)


# ----------------------------------------------------------
# 1) Validation : le mode sin(pi x) sin(pi y) décroît en exp(-2 pi^2 t)
# ----------------------------------------------------------
T0 = (np.sin(np.pi * X) * np.sin(np.pi * Y)).ravel()
t_final = 0.02
print("1) Validation sur la solution exacte (t = %.2f)" % t_final)
for nom, r in [("explicite, r = 0,24", 0.24), ("Crank-Nicolson, r = 2", 2.0)]:
    dt = r * h**2
    n_pas = int(round(t_final / dt))
    T = T0.copy()
    pas = solveur_crank_nicolson(r) if r > 0.25 else (lambda T: pas_explicite(T, r))
    for _ in range(n_pas):
        T = pas(T)
    exact = T0 * np.exp(-2 * np.pi**2 * n_pas * dt)
    erreur = np.max(np.abs(T - exact)) / np.max(exact)
    print(f"   {nom:24s}: {n_pas:4d} pas, erreur relative max = {erreur:.1e}")

# ----------------------------------------------------------
# Condition initiale : deux sources chaudes
# ----------------------------------------------------------
disque = ((X - 0.32)**2 + (Y - 0.36)**2 < 0.14**2).astype(float)
tache = np.exp(-((X - 0.68)**2 + (Y - 0.64)**2) / (2 * 0.07**2))
T_init = (disque + tache).ravel()

# ----------------------------------------------------------
# 2) Stabilité : même problème, seul le pas de temps change
# ----------------------------------------------------------
print("\n2) Stabilité : température maximale au cours du calcul")
n_pas = 300
historiques = {}
for nom, r, implicite in [("Explicite, r = 0,24 (stable)", 0.24, False),
                          ("Explicite, r = 0,26 (instable)", 0.26, False),
                          ("Crank-Nicolson, r = 2", 2.0, True)]:
    pas = solveur_crank_nicolson(r) if implicite else (lambda T, r=r: pas_explicite(T, r))
    T = T_init.copy()
    t_max = [np.max(np.abs(T))]
    for n in range(n_pas):
        T = pas(T)
        t_max.append(np.max(np.abs(T)))
    historiques[nom] = np.array(t_max)
    depasse = np.argmax(historiques[nom] > 1e6) if np.any(historiques[nom] > 1e6) else None
    msg = f"dépasse 10^6 au pas {depasse}" if depasse else f"max final = {t_max[-1]:.3f}"
    print(f"   {nom:32s}: {msg}")

plt.figure(figsize=(7, 4.2))
for nom, hist in historiques.items():
    plt.semilogy(hist, label=nom, lw=1.6)
plt.axhline(1, color="gray", ls=":", lw=1)
plt.xlabel("Numéro du pas de temps")
plt.ylabel("Température maximale (unités réduites)")
plt.title("Limite de stabilité du schéma explicite : r = 1/4")
plt.legend()
plt.grid(True, which="both", alpha=0.3)
plt.tight_layout()
plt.savefig("figures/projet3_stabilite.png", dpi=150)

# ----------------------------------------------------------
# 3) Évolution du champ de température (Crank-Nicolson, r = 2)
# ----------------------------------------------------------
pas_cn = solveur_crank_nicolson(2.0)
dt = 2.0 * h**2
instants = [0, 4, 15, 45]                    # en nombre de pas
T = T_init.copy()
captures = {0: T.copy()}
for n in range(1, max(instants) + 1):
    T = pas_cn(T)
    if n in instants:
        captures[n] = T.copy()

fig, axes = plt.subplots(1, 4, figsize=(15, 3.8))
for ax, n in zip(axes, instants):
    im = ax.imshow(captures[n].reshape(N, N), origin="lower", extent=[0, 1, 0, 1],
                   cmap="inferno", vmin=0, vmax=1)
    ax.set_title(f"t = {n * dt:.4f}")
    ax.set_xlabel("x")
axes[0].set_ylabel("y")
fig.colorbar(im, ax=axes, shrink=0.85, label="T (unités réduites)")
plt.savefig("figures/projet3_diffusion.png", dpi=150, bbox_inches="tight")
print("\nFigures enregistrées dans le dossier figures/")
plt.show()
