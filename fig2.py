"""Data of Fig. 2 of the Letter: growth rate of a sideband on the two-beam pendulum; inset, a sideband in a two-beam box.
Run:  python3 fig2.py     (30 s; writes output/fig2.npz)"""
import os, numpy as np
import fastflavor as ff

a, b = 1.0, 0.5                          # the two beams
eps = 1e-3                               # seed of the main mode
K_main = -(a + b)                        # main mode at the band peak, k = K + a + b = 0
qs = np.linspace(0.05, 2.6, 27)          # sideband wavenumbers
L, n_main, n_side = 8.0, -2, -1          # inset: box with three band modes; main mode and its neighbor
eps_box, eps_side = 1e-2, 1e-14          # their seeds

# main panel: lambda from the one-period map (numerics) against gamma_sb - ln(1/kappa)/T (theory)
T, lam = ff.floquet(K_main, eps, qs, a, b)
q = np.linspace(1e-4, 2.6, 600); kap, gamma_sb = ff.kappa(K_main, q, a, b)
lam_theory = np.where(gamma_sb > 0, gamma_sb + np.log(np.clip(kap, 1e-300, None))/T, 0)

# inset: amplitudes of the main mode and its neighbor in a two-beam box
t_box, amp, Mz = ff.two_beam_box(L, n_main, n_side, eps_box, eps_side, a, b)
T_box, lam_box = ff.floquet(2*np.pi*n_main/L, eps_box, [2*np.pi*abs(n_side - n_main)/L], a, b)
gamma_sb_box = float(ff.kappa(2*np.pi*n_main/L, 2*np.pi*abs(n_side - n_main)/L, a, b)[1])

os.makedirs("output", exist_ok=True)
np.savez("output/fig2.npz", qs=qs, lam=lam, T=T, q=q, gamma_sb=gamma_sb, kappa=kap, lam_theory=lam_theory,
         t_box=t_box, amp_main=amp[:, 0], amp_sideband=amp[:, 1], Mz=Mz,
         T_box=T_box, lam_box=lam_box[0], gamma_sb_box=gamma_sb_box)
print(f"main panel: period T = {T:.2f};  inset: T = {T_box:.2f}, gamma_sb = {gamma_sb_box:.3f}, lambda = {lam_box[0]:.3f}")
print("lambda(q), numerics:", np.round(lam, 4))
