import matplotlib.pyplot as plt

from analysis import plot_reweighted
import main

# ============= Task 2 =============

M = 1_000_000
N = 100

ens = main.Ensemble(M,N)
ens.generate()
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
plt.savefig("./results/Result_Task_II.png")
plt.show()

