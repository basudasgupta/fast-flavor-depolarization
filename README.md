# Code for the numerical results of "Why Fast Flavor Waves Depolarize"

B. Dasgupta, arXiv:2612.20101 [hep-ph]. The companion paper, arXiv:2612.20102, has its own code at
https://github.com/basudasgupta/fast-flavor-depolarization-extended.

The Python code that computes the data shown in Figs. 2-4 of the Letter. Fig. 1 is a schematic and needs no
calculation. Units: mu = sqrt(2) G_F n_nu = 1.

Requirements: Python 3 with numpy and scipy (tested with numpy 2.0 and scipy 1.13).

| file | what it is | run time |
|---|---|---|
| `fastflavor.py` | all the physics: box solvers, linear and quasi-linear theory, the closed form | |
| `fig2.py` | Fig. 2: sideband growth rate on the two-beam pendulum; inset: a sideband in a two-beam box | 30 s |
| `fig3.py` | Fig. 3: end state of a box against quasi-linear theory, the empirical shape and the closed form | 5 min |
| `fig4.py` | Fig. 4: one minority slice and its image, from the closed form | 1 s |

Run `python3 fig2.py` (or `fig3.py`, `fig4.py`) in this folder. Each script states its inputs at the top, computes,
prints a few key numbers, and saves every curve of the figure in `output/figN.npz` (read it with
`numpy.load`; the array names say what each is).

## What `fastflavor.py` contains

- `box`: the continuum box. It solves (d/dt + v d/dx) P = (P_0 - v P_1) x P by a second-order (Strang) split step:
  streaming exactly in Fourier space (`numpy.fft`), precession as an exact rotation about the field at the midpoint
  of the step, and the length of each flavor vector restored after each step.
- `unstable_mode`: the complex frequency of a box mode, from the eigenvalues of the linearized equation on the
  velocity grid (`numpy.linalg.eigvals`).
- `qlt`: quasi-linear theory integrated in time for the unstable box modes, each frequency followed by Newton's
  method on the dispersion relation.
- `closed_form`: the depolarization profile p(v) from the initial G(v) alone; `resonant_modes` gives the mode
  resonant at each velocity. `empirical`: the shape of Xiong et al. (2023).
- `two_beam_box`, `pendulum`, `floquet`, `kappa`: two beams. The box; the pendulum of one mode and its period; the
  period-averaged growth rate of a sideband from the one-period map (`scipy.integrate.solve_ivp`); the return
  fraction.

## Inputs of the figures

- Fig. 2: beams a = 1, b = 0.5; main mode at the band peak, seed 1e-3; 27 sideband wavenumbers from 0.05 to 2.6.
  Inset: box of length 8 (three band modes), 160 points, time step 0.005, main mode seeded at 1e-2 and its neighbor
  at 1e-14.
- Fig. 3: G = exp(-2(1-v)^2) - 0.05; box of length 400, 1024 x 128 points in x and v, time step 0.1, seed noise 1e-6
  (random seed 1); p is the average over 250 < t < 400. The quasi-linear curve uses the same modes and velocity bins
  and switches a mode off when its growth rate falls below 2e-4. The box is run twice, with the seed noise drawn on
  64 velocity bins (main panel) and on 128 (inset): two noise realizations of the same box.
- Fig. 4: G = exp(-2(1-v)^2) - 0.1 on 1200 velocity bins; slice -0.37 < v' < -0.27.

## License

MIT; see `LICENSE`.
