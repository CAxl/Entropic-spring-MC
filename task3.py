import numpy as np
import matplotlib.pyplot as plt

import analysis
import main

# ============== Task 3 ==============
M = 5000
N = 100

forces = np.linspace(-10, 10, 100)

L_mean = []
L_std = []

L_mean_th = []

for f in forces:

    ens = main.Ensemble(M, N)
    ens.generate(f=f)

    L_mean.append(np.mean(ens.lengths)) # shape(ens.lengths) == (M,) one length per rubber band (row in ens)
    L_std.append(np.std(ens.lengths))

    L_mean_th.append(analysis.mean_extension_th(ens, f))

L_mean = np.array(L_mean)
L_std = np.array(L_std)

L_mean_th = np.array(L_mean_th)


plt.plot(forces, L_mean, label="Sampled mean length") # looks like a tanh!
plt.plot(forces, L_mean_th, ls = "-.", color="black", alpha = 0.5,  label="Theory")
plt.xlabel("f")
plt.ylabel(r"Mean extension, $\langle L\rangle(f)$")
plt.legend()
plt.savefig("./results/Mean_extension1.png")
plt.show()

# ----------- linear fit ------------
mask = np.abs(forces) < 0.5
L_lin = L_mean[mask]
f_lin = forces[mask]

k, b = np.polyfit(f_lin, L_lin, 1)

# theoretical slope
beta = 1
k_th = beta / (ens.N * ens.a**2)

print("Sampled linear coefficient, k = ", round(1/k, 5)) # f = kL (Hooke's law)
# print("intercept, b = ", b)
print("Theoretical slope, k_th = ", k_th)


# ------- plot linear fit -------
L_fit = k * forces + b

mask2 = np.abs(forces) < 2.5

plt.plot(forces, L_mean, label="Sampled mean length")
plt.plot(forces, L_mean_th, ls="-.", color="black", alpha=0.5, label="Theory")
plt.plot(forces[mask2], L_fit[mask2], "--", label=f"Linear fit (k={k:.3f})")

plt.xlabel("f")
plt.ylabel(r"Mean extension, $\langle L\rangle(f)$")
plt.legend()
plt.grid()
plt.savefig("./results/Mean_extension1_linfit.png")
plt.show()


