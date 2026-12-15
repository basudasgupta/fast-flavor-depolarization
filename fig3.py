"""Data of Fig. 3 of the Letter: end state of a box with G = exp(-2(1-v)^2) - 0.05, against quasi-linear theory
integrated in time, the empirical shape of Xiong et al., and the closed form. Inset: minority lepton number against time.
Run:  python3 fig3.py     (about 5 minutes; writes output/fig3.npz)"""
import os, numpy as np
import fastflavor as ff

Nv = 128; v, dv = ff.vgrid(Nv)
G = np.exp(-2*(1 - v)**2) - 0.05         # initial lepton number
L, Nx, dt = 400.0, 1024, 0.1             # box length, points in x, time step
eps, seed = 1e-6, 1                      # seed noise: relative size, random seed
t_lo, t_hi = 250.0, 400.0                # the end state is the average over t_lo < t < t_hi

t, M = ff.box(G, L, Nx, dt, tmax=t_hi, eps=eps, seed=seed, noise_Nv=64)      # main panel: noise on 64 velocity bins
t2, M2 = ff.box(G, L, Nx, dt, tmax=t_hi, eps=eps, seed=seed, noise_Nv=128)   # inset: another noise realization
tq, Mq, Ks, P = ff.qlt(G, L, Nx, eps=eps, tmax=900.)

mino = G < 0                                                                     # minority side
p_box = M[(t > t_lo) & (t < t_hi)].mean(0)/G
p_qlt = Mq[-1]/G; p_cf = ff.closed_form(G, v); p_emp = ff.empirical(G, v)
I_box = M2[:, mino].sum(1)/G[mino].sum(); I_qlt = Mq[:, mino].sum(1)/G[mino].sum()   # minority lepton number
rms = lambda p: np.sqrt((((p - p_box)[~mino])**2*G[~mino]).sum()/G[~mino].sum())  # G-weighted, majority side

os.makedirs("output", exist_ok=True)
np.savez("output/fig3.npz", v=v, G=G, p_box=p_box, p_qlt=p_qlt, p_closed_form=p_cf, p_empirical=p_emp,
         t_box=t2, I_box=I_box, t_qlt=tq, I_qlt=I_qlt, Ks=Ks)
print(f"{len(Ks)} band modes;  minority residual in the box {(M[(t > t_lo) & (t < t_hi)].mean(0)[mino].sum()/G[mino].sum()):+.3f}")
print(f"rms deviation of p from the box: closed form {rms(p_cf):.4f}, quasi-linear {rms(p_qlt):.4f}, empirical {rms(p_emp):.4f}")
