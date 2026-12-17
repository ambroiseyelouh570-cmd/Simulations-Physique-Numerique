# Simulations en physique numérique

**Fafadji Ambroise YELOUH**, étudiant en Licence 3 Physique fondamentale et applications à l'Université Bourgogne Europe (Dijon).
Je recherche une **alternance (contrat d'apprentissage) à partir de septembre 2027** en mécanique des fluides, énergie ou environnement.

✉️ ambroiseyelouh570@gmail.com

## 📄 Mon portfolio de projets

<a href="./Portfolio_Fafadji_Ambroise_YELOUH.pdf"><img src="figures/portfolio_couverture.png" width="300" align="right" alt="Couverture du portfolio"></a>

**[➡️ Ouvrir le portfolio complet (PDF, 10 pages)](./Portfolio_Fafadji_Ambroise_YELOUH.pdf)**

En 10 pages : ma démarche de travail, les trois projets détaillés (équations, méthode, validation, figures) et ce que ces compétences apportent en entreprise.

<br clear="right">

---

Ce dépôt rassemble trois projets de simulation réalisés en licence, de l'équation physique jusqu'au résultat validé. Chaque script compare ses résultats à une solution de référence.

| Projet | Physique | Méthode numérique | Code | Résultat de validation |
| --- | --- | --- | --- | --- |
| 1. Puits quantique | Équation de Schrödinger stationnaire | Différences finies, problème aux valeurs propres | [MATLAB](./puits_quantique_convergence.m) | Erreur relative 5×10⁻⁶ sur E₁, ordre 2,00 mesuré |
| 2. Écoulement en conduite | Poiseuille, pertes de charge, Colebrook-White | Différences finies radiales, Newton-Raphson | [MATLAB](./ecoulement_conduite_poiseuille.m) · [Python](./ecoulement_conduite.py) | Profil exact à 7×10⁻¹⁶ près, Colebrook résolu en 4 itérations (départ compris) |
| 3. Thermique | Équation de la chaleur 2D, échangeurs | Euler explicite, Crank-Nicolson, méthode NUT | [Python](./diffusion_thermique_2D.py) · [Python](./echangeurs_NUT.py) | Seuil de stabilité r = 1/4 retrouvé, Crank-Nicolson stable à r = 2 |

---

## 1. Résolution spectrale d'un puits de potentiel infini

**Code :** [`puits_quantique_convergence.m`](./puits_quantique_convergence.m) (MATLAB)

L'équation de Schrödinger stationnaire est discrétisée par différences finies centrées. Elle devient un problème matriciel aux valeurs propres H ψ = E ψ, avec H tridiagonale symétrique. Les énergies calculées sont comparées à la solution exacte E_n = n²π²ħ²/(2mL²).

| Niveau n | E exacte | E numérique (N = 400) | Erreur relative |
| --- | --- | --- | --- |
| 1 | 4,9348 | 4,9348 | 5,1 × 10⁻⁶ |
| 2 | 19,7392 | 19,7388 | 2,0 × 10⁻⁵ |
| 3 | 44,4132 | 44,4112 | 4,6 × 10⁻⁵ |
| 4 | 78,9568 | 78,9504 | 8,2 × 10⁻⁵ |
| 5 | 123,3701 | 123,3543 | 1,3 × 10⁻⁴ |

L'erreur suit la loi (nπh)²/12 et l'ordre de convergence mesuré vaut 2,00, comme le prévoit la théorie.

<img src="figures/projet1_etats_propres.png" width="49%"> <img src="figures/projet1_convergence.png" width="40%">

## 2. Écoulements visqueux en conduite et pertes de charge

**Code :** [`ecoulement_conduite_poiseuille.m`](./ecoulement_conduite_poiseuille.m) (MATLAB) et [`ecoulement_conduite.py`](./ecoulement_conduite.py) (Python)

- **Régime laminaire :** l'équation de Navier-Stokes en coordonnées cylindriques est résolue par différences finies sur 12 nœuds. L'écart à la parabole de Poiseuille est de 7×10⁻¹⁶, soit la précision machine. Le schéma d'ordre 2 est exact pour une parabole, car sa dérivée quatrième est nulle.
- **Régime turbulent :** l'équation de Colebrook-White, implicite, est résolue par Newton-Raphson sur x = 1/√f. Pour Re = 10⁵ et ε/D = 10⁻⁴, le résidu passe de 3×10⁻¹ à 5×10⁻⁴, 10⁻⁹, puis à la précision machine (f = 0,0185).
- **Application :** le diagramme de Moody est reconstruit par le calcul, puis le script calcule les pertes de charge régulières et singulières d'une conduite.

<img src="figures/projet2_poiseuille.png" width="32%"> <img src="figures/projet2_moody.png" width="40%"> <img src="figures/projet2_newton.png" width="25%">

## 3. Diffusion thermique 2D et échangeurs de chaleur

**Code :** [`diffusion_thermique_2D.py`](./diffusion_thermique_2D.py) et [`echangeurs_NUT.py`](./echangeurs_NUT.py) (Python)

- **Validation :** sur le mode sin(πx) sin(πy), dont la solution exacte est connue, l'erreur relative reste inférieure à 2×10⁻⁴.
- **Stabilité :** même problème, seul le pas de temps change. Le schéma explicite est stable à r = 0,24 et explose à r = 0,26, où la température dépasse 10⁶ au 259e pas. Crank-Nicolson, dont la matrice est factorisée une seule fois, reste stable à r = 2, avec un pas de temps 8 fois plus grand.
- **Échangeurs :** la méthode NUT donne l'efficacité en co-courant et en contre-courant. Pour Cr = 1, le co-courant plafonne à 0,5 alors que le contre-courant tend vers 1.

<img src="figures/projet3_stabilite.png" width="55%"> <img src="figures/projet3_echangeurs_NUT.png" width="40%">

<img src="figures/projet3_diffusion.png" width="95%">

---

## Lancer les codes

- **MATLAB :** ouvrir le fichier `.m` et cliquer sur *Run* (MATLAB R2016b ou plus récent, car les scripts contiennent une fonction locale en fin de fichier).
- **Python :** `pip install numpy scipy matplotlib`, puis `python diffusion_thermique_2D.py` (même chose pour les autres scripts).

Les figures sont enregistrées dans le dossier `figures/`.
