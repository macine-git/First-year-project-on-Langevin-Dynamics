# Dynamique de Langevin pour l'échantillonnage de mesures de Gibbs

Étude numérique de trois méthodes d'échantillonnage fondées sur la dynamique de Langevin : **Langevin suramorti (Euler–Maruyama)**, **Langevin cinétique (Euler–Maruyama)** et le **schéma de splitting BAOAB**. Elles servent à échantillonner des lois de la forme
$\mu(dx) \propto e^{-U(x)/k_BT}\,dx$, comme en statistique bayésienne ou en dynamique moléculaire.

Projet de recherche de première année à l'**École des Ponts ParisTech**, encadré par Paul Invernizzi ([CERMICS](https://cermics-lab.enpc.fr/)).
📄 [Rapport complet](report/rapport_langevin.pdf)

<p align="center">
  <img src="figures/tv_vs_particles_loglog.png" width="520" alt="Palier de la distance TV en fonction du nombre de particules, échelle log-log">
</p>

## Questions étudiées

1. **Convergence en loi (cible gaussienne 1D).** À quelle vitesse la loi de $X_t$ s'approche-t-elle de $\mathcal N(0,1)$, et qu'est-ce qui limite la précision que l'on peut réellement mesurer ?
2. **Potentiel double-puits multidimensionnel.** Les méthodes retrouvent-elles $\mathbb E_\mu[V]$ pour $V(q)=\sum_i \left(\tfrac{q_i^4}{4}-\tfrac{q_i^2}{2}\right)$, un cas test métastable classique, et en quoi les dynamiques suramortie et cinétique diffèrent-elles ?
3. **Moyennes ergodiques.** À quelle vitesse la moyenne temporelle $\frac1t\int_0^t X_s\,ds$ converge-t-elle vers la moyenne spatiale, et comment le mesurer quand la loi limite est une masse de Dirac ?

## Principaux résultats

### 1. Convergence en loi : l'erreur mesurée est du bruit Monte Carlo
Les trois schémas atteignent $\mathcal N(0,1)$ en quelques unités de temps. Ensuite, la distance en variation totale entre l'histogramme de $X_T$ et la cible **ne diminue plus** :

<p align="center"><img src="figures/tv_vs_time.png" width="620" alt="Distance TV en fonction du temps"></p>

Ce palier ne vient pas de la dynamique. C'est l'erreur statistique due à l'estimation d'une densité à partir de $N$ échantillons, et il décroît en $N^{-1/2}$. Une régression log-log sur $N = 10^2 \dots 10^5$ particules (figure du haut) donne :

| Schéma | Pente | $R^2$ |
|---|---|---|
| Suramorti | −0,493 | 0,9997 |
| Cinétique | −0,491 | 0,9988 |
| BAOAB | −0,491 | 0,9996 |

*Conséquence :* avec $dt = 0{,}01$, le biais de discrétisation en $O(dt)$ reste sous ce plancher (≈ 0,03 pour $N=10^4$). Cette métrique ne permet donc pas de départager les trois schémas.

### 2. Double-puits et 3. moyennes ergodiques (résultats du rapport, code à venir)
| Expérience | Résultat |
|---|---|
| Valeur de référence de $\mathbb E_\mu[V]$ | Quadrature numérique : **−0,104**. Vérification par MCMC avec `emcee` (50 walkers, 10 000 pas) : **−0,091**. |
| Erreur sur l'énergie de la moyenne cumulée | BAOAB a un pic initial plus faible (≈ 0,7 contre ≈ 1,0 pour Euler–Maruyama) et une erreur stationnaire de l'ordre de $10^{-2}$. |
| Moyenne ergodique, 1D | Convergence presque sûre vers 0 avec des fluctuations en $O(1/\sqrt t)$. Comme la distance TV exacte à $\delta_0$ vaut toujours 1, on utilise une version *discrétisée* $\mathbb P(\lvert\bar X_t\rvert>\epsilon)$ ($\epsilon=0{,}15$). Elle passe de ≈ 0,8 à ≈ 0 vers $T\approx1000$ pour les trois schémas. |

## Schémas implémentés

| Schéma | Mise à jour |
|---|---|
| Suramorti (Euler–Maruyama) | $X_{n+1} = X_n - \nabla U(X_n)\,\Delta t + \sqrt{2k_BT\,\Delta t}\,\xi_n$ |
| Cinétique (Euler–Maruyama) | $X_{n+1} = X_n + V_n\Delta t,\quad V_{n+1} = V_n - (\nabla U(X_n) + \gamma V_n)\Delta t + \sqrt{2\gamma k_BT\,\Delta t}\,\xi_n$ |
| BAOAB (Leimkuhler & Matthews, 2013) | demi-impulsion **B**, demi-pas de position **A**, pas exact d'Ornstein–Uhlenbeck **O**, demi-pas **A**, demi-impulsion **B** |

Tous les schémas sont vectorisés sur les particules : un seul vecteur de taille $N$ est gardé en mémoire, et les positions sont enregistrées aux instants demandés.

<p align="center"><img src="figures/trajectories.png" width="900" alt="Une trajectoire par schéma"></p>

## Organisation du dépôt

```
langevin-bayesian-sampling/
├── langevin/
│   ├── schemes.py          # intégrateurs suramorti, cinétique, BAOAB
│   ├── potentials.py       # potentiels et gradients
│   └── metrics.py          # distance TV à partir d'un histogramme
├── experiments/
│   └── gaussian_1d.py      # Partie 1 : toutes les figures ci-dessus
├── notebooks/
│   └── part1_exploration.ipynb   # notebook exploratoire d'origine
├── figures/
├── report/rapport_langevin.pdf
└── requirements.txt
```

## Reproduire les résultats

```bash
pip install -r requirements.txt
python experiments/gaussian_1d.py           # ~1 min, écrit les figures dans figures/
python experiments/gaussian_1d.py --quick   # ~5 s, vérification rapide
```

## Limites et pistes
- **Séparer le biais de discrétisation du bruit Monte Carlo.** Faire varier $\Delta t$ et comparer la variance stationnaire empirique à sa valeur exacte (par exemple $2/(2-\Delta t)$ pour Euler–Maruyama suramorti avec $U=x^2/2$).
- Comparer les schémas à coût de calcul égal et mesurer les temps d'autocorrélation / la taille effective d'échantillon.
- Étudier l'effet du coefficient de friction $\gamma$ et utiliser d'autres distances (Wasserstein).

## Auteurs
Macine Aksoum, Baptiste Guyot, Ayoub Iharchine, Mouad Lakhal. Encadrement : Paul Invernizzi (CERMICS, École des Ponts).

<!-- TODO : une ligne sur ta contribution, par ex. « Ma partie : ... » -->

## Références
1. B. Leimkuhler, C. Matthews. *Rational construction of stochastic numerical methods for molecular sampling.* AMRX, 2013.
2. T. Lelièvre, M. Rousset, G. Stoltz. *Free Energy Computations: A Mathematical Perspective.* Imperial College Press, 2010.
3. G. A. Pavliotis. *Stochastic Processes and Applications.* Springer, 2014.
4. D. Foreman-Mackey et al. *emcee: The MCMC Hammer.* PASP, 2013.
5. D. A. Levin, Y. Peres, E. L. Wilmer. *Markov Chains and Mixing Times.* AMS, 2009.
