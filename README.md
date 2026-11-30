# Langevin Dynamics for Sampling Gibbs Measures

Numerical study of three Langevin-based samplers (**overdamped Euler–Maruyama**, **kinetic (underdamped) Euler–Maruyama** and the **BAOAB splitting scheme**) used to sample probability measures of the form
$\mu(dx) \propto e^{-U(x)/k_BT}\,dx$, as in Bayesian statistics and molecular dynamics.

First-year research project at **École des Ponts ParisTech**, supervised by Paul Invernizzi ([CERMICS](https://cermics-lab.enpc.fr/)).
📄 [Full report (French)](report/rapport_langevin.pdf)

<p align="center">
  <img src="figures/tv_vs_particles_loglog.png" width="520" alt="TV plateau vs number of particles, log-log">
</p>

## Questions studied

1. **Convergence in law (1D Gaussian target).** How fast does the law of $X_t$ approach $\mathcal N(0,1)$, and what limits the precision we can actually measure?
2. **Multidimensional double-well potential.** Do the samplers recover $\mathbb E_\mu[V]$ for $V(q)=\sum_i \left(\tfrac{q_i^4}{4}-\tfrac{q_i^2}{2}\right)$, a standard metastable benchmark, and how do overdamped and underdamped dynamics differ?
3. **Ergodic averages.** How fast does the time average $\frac1t\int_0^t X_s\,ds$ converge to the spatial mean, and how can that be measured when the limit law is a Dirac mass?

## Key results

### 1. Convergence in law: the error we measure is Monte Carlo noise
All three schemes reach $\mathcal N(0,1)$ within a few time units, after which the total variation distance between the histogram of $X_T$ and the target **stops decreasing**:

<p align="center"><img src="figures/tv_vs_time.png" width="620" alt="TV distance vs time"></p>

That plateau does not come from the dynamics. It is the statistical error of estimating a density from $N$ samples, and it scales as $N^{-1/2}$. A log-log fit over $N = 10^2 \dots 10^5$ particles (figure above) gives:

| Scheme | Slope | $R^2$ |
|---|---|---|
| Overdamped | −0.493 | 0.9997 |
| Kinetic | −0.491 | 0.9988 |
| BAOAB | −0.491 | 0.9996 |

*Consequence:* with $dt = 0.01$, the $O(dt)$ discretization bias is hidden below this floor (≈0.03 for $N=10^4$), so this metric cannot tell the three schemes apart.

### 2. Double well and 3. ergodic averages (from the report, code coming soon)
| Experiment | Result |
|---|---|
| Reference value of $\mathbb E_\mu[V]$ | Numerical quadrature: **−0.104**. MCMC cross-check with `emcee` (50 walkers, 10,000 steps): **−0.091**. |
| Energy error of the cumulative average | BAOAB has a smaller initial transient (≈0.7 vs ≈1.0 for Euler–Maruyama) and a stationary error of about $10^{-2}$. |
| Ergodic average, 1D | Converges a.s. to 0 with $O(1/\sqrt t)$ fluctuations. Because the exact TV distance to $\delta_0$ is always 1, we used a *discretized* version $\mathbb P(\lvert\bar X_t\rvert>\epsilon)$ ($\epsilon=0.15$). It drops from ≈0.8 to ≈0 by $T\approx1000$ for all three schemes. |

## Schemes implemented

| Scheme | Update |
|---|---|
| Overdamped (Euler–Maruyama) | $X_{n+1} = X_n - \nabla U(X_n)\,\Delta t + \sqrt{2k_BT\,\Delta t}\,\xi_n$ |
| Kinetic (Euler–Maruyama) | $X_{n+1} = X_n + V_n\Delta t,\quad V_{n+1} = V_n - (\nabla U(X_n) + \gamma V_n)\Delta t + \sqrt{2\gamma k_BT\,\Delta t}\,\xi_n$ |
| BAOAB (Leimkuhler & Matthews, 2013) | half kick **B**, half drift **A**, exact Ornstein–Uhlenbeck step **O**, half drift **A**, half kick **B** |

All schemes are vectorized over particles: only one vector of size $N$ is kept in memory, and positions are recorded at the requested times.

<p align="center"><img src="figures/trajectories.png" width="900" alt="One trajectory per scheme"></p>

## Repository structure

```
langevin-bayesian-sampling/
├── langevin/
│   ├── schemes.py          # overdamped, kinetic, BAOAB integrators
│   ├── potentials.py       # potentials and gradients
│   └── metrics.py          # histogram-based TV distance
├── experiments/
│   └── gaussian_1d.py      # Part 1: all figures above
├── notebooks/
│   └── part1_exploration.ipynb   # original exploratory notebook
├── figures/
├── report/rapport_langevin.pdf
└── requirements.txt
```

## Reproducing the results

```bash
pip install -r requirements.txt
python experiments/gaussian_1d.py           # ~1 min, writes figures/
python experiments/gaussian_1d.py --quick   # ~5 s sanity check
```

## Limitations and next steps
- **Separate discretization bias from Monte Carlo noise.** Sweep $\Delta t$ and compare the empirical stationary variance with its closed form (for example $2/(2-\Delta t)$ for overdamped Euler–Maruyama on $U=x^2/2$).
- Compare schemes at equal computational cost and measure autocorrelation times / effective sample size.
- Study the effect of the friction $\gamma$ and use other distances (Wasserstein).

## Authors
Macine Aksoum, Baptiste Guyot, Ayoub Iharchine, Mouad Lakhal. Supervised by Paul Invernizzi (CERMICS, École des Ponts).

<!-- TODO: one line on your own contribution, e.g. "My part: ..." -->

## References
1. B. Leimkuhler, C. Matthews. *Rational construction of stochastic numerical methods for molecular sampling.* AMRX, 2013.
2. T. Lelièvre, M. Rousset, G. Stoltz. *Free Energy Computations: A Mathematical Perspective.* Imperial College Press, 2010.
3. G. A. Pavliotis. *Stochastic Processes and Applications.* Springer, 2014.
4. D. Foreman-Mackey et al. *emcee: The MCMC Hammer.* PASP, 2013.
5. D. A. Levin, Y. Peres, E. L. Wilmer. *Markov Chains and Mixing Times.* AMS, 2009.
