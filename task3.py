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

    L_mean.append(np.mean(ens.lengths))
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
plt.show()



