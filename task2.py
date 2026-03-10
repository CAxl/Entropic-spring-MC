import matplotlib.pyplot as plt
import numpy as np

from analysis import plot_reweighted
import main

# ============= Task 2 =============
M = 1_000_000
N = 100

ens = main.Ensemble(M,N)
ens.generate()

# ---------- small forces ----------

forces = [0.01, 0.05, 0.1]

fig, (ax1, ax2) = plt.subplots(2,1)
for f in forces:
    plot_reweighted(ens, f, ax1, ax2)

ax1.set_ylabel(r"$P_f(L)$")
ax1.legend()

ax2.set_ylim(0.8, 1.2)
ax2.axhline(1, color="black", ls="-.", alpha=0.8)
ax2.set_ylabel("Ratio MC/Exact")
ax2.set_xlabel("L")
ax2.legend()

plt.tight_layout()
plt.savefig("./results/Result_Task_IIa.png")
plt.show()


# ---------- biggr forces ----------

forces = [0.1, 0.5, 1.0]

fig, (ax1, ax2) = plt.subplots(2,1)
for f in forces:
    plot_reweighted(ens, f, ax1, ax2)

ax1.set_ylabel(r"$P_f(L)$")
ax1.legend()

ax2.set_ylim(0.8, 1.2)
ax2.axhline(1, color="black", ls="-.", alpha=0.8)
ax2.set_ylabel("Ratio MC/Exact")
ax2.set_xlabel("L")
ax2.legend()

plt.tight_layout()
plt.savefig("./results/Result_Task_IIb.png")
plt.show()


# ---------- diagnosis ----------

fs = np.linspace(-2,2,1000)

mu_vals = []
for f in fs:
    mu_vals.append(ens.weights(f)["mu_eff"])
mu_v_M = np.array(mu_vals) / M

plt.plot(fs, mu_v_M)
plt.xlabel(r"$f$")
plt.ylabel(r"$\mu_{eff} / M$")
plt.yscale("log")
plt.savefig("./results/eff_samples_diagnosis.png")
plt.show()






