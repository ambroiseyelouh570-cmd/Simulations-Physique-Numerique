"""
============================================================
 PROJET 3b : Dimensionnement d'échangeurs par la méthode NUT
 ----------------------------------------------------------
 Auteur : Fafadji Ambroise YELOUH  |  Novembre 2025, revu décembre 2026
 Outil  : Python (NumPy, Matplotlib)
 ----------------------------------------------------------
   NUT = UA / C_min    (nombre d'unités de transfert)
   Cr  = C_min / C_max (rapport des débits de capacité thermique)
   Efficacité eps = puissance échangée / puissance maximale possible

   Co-courant     : eps = (1 - exp(-NUT (1 + Cr))) / (1 + Cr)
   Contre-courant : eps = (1 - exp(-NUT (1 - Cr))) / (1 - Cr exp(-NUT (1 - Cr)))
                    et, pour Cr = 1 : eps = NUT / (1 + NUT)
============================================================
"""
import os
import numpy as np
import matplotlib.pyplot as plt


def eps_co_courant(nut, cr):
    return (1 - np.exp(-nut * (1 + cr))) / (1 + cr)


def eps_contre_courant(nut, cr):
    if abs(cr - 1) < 1e-12:
        return nut / (1 + nut)
    e = np.exp(-nut * (1 - cr))
    return (1 - e) / (1 - cr * e)


# ----------------------------------------------------------
# Courbes d'efficacité
# ----------------------------------------------------------
nut = np.linspace(0, 5, 300)
couleurs = {0.0: "tab:blue", 0.5: "tab:green", 1.0: "tab:orange"}
plt.figure(figsize=(6.5, 4.5))
for cr, c in couleurs.items():
    plt.plot(nut, eps_contre_courant(nut, cr), color=c, lw=1.8, label=f"Cr = {cr:g}, contre-courant")
    plt.plot(nut, eps_co_courant(nut, cr), color=c, lw=1.4, ls="--", label=f"Cr = {cr:g}, co-courant")
plt.xlabel("NUT = UA / C_min")
plt.ylabel("Efficacité ε")
plt.title("Efficacité d'un échangeur (méthode NUT)")
plt.ylim(0, 1.02)
plt.grid(alpha=0.3)
plt.legend(fontsize=8, loc="lower right")
plt.tight_layout()
os.makedirs("figures", exist_ok=True)
plt.savefig("figures/projet3_echangeurs_NUT.png", dpi=150)

# ----------------------------------------------------------
# Quelques valeurs à retenir
# ----------------------------------------------------------
print("Efficacité pour Cr = 1 :")
for n in [1, 3, 5, 50]:
    print(f"   NUT = {n:2d} : co-courant {eps_co_courant(n, 1):.3f} | "
          f"contre-courant {eps_contre_courant(n, 1):.3f}")
print("-> le co-courant plafonne à 0,5, le contre-courant tend vers 1.")

# ----------------------------------------------------------
# Exemple de dimensionnement (eau chaude / eau froide)
# ----------------------------------------------------------
cp = 4180.0                      # J/(kg.K)
m_chaud, m_froid = 0.5, 0.25     # débits massiques (kg/s)
Tc_e, Tf_e = 80.0, 15.0          # températures d'entrée (°C)
U, A = 800.0, 4.0                # coefficient d'échange (W/m2/K) et surface (m2)
C_ch, C_fr = m_chaud * cp, m_froid * cp
C_min, C_max = min(C_ch, C_fr), max(C_ch, C_fr)
NUT, Cr = U * A / C_min, C_min / C_max
for nom, fonction in [("co-courant", eps_co_courant), ("contre-courant", eps_contre_courant)]:
    eps = fonction(NUT, Cr)
    P = eps * C_min * (Tc_e - Tf_e)
    print(f"\nExemple {nom} : NUT = {NUT:.2f}, Cr = {Cr:.2f}, eps = {eps:.3f}")
    print(f"   puissance échangée = {P / 1000:.1f} kW, "
          f"sortie froide = {Tf_e + P / C_fr:.1f} °C, sortie chaude = {Tc_e - P / C_ch:.1f} °C")
plt.show()
