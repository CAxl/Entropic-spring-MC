import matplotlib.pyplot as plt

from analysis import plotEnsemble

# ========= Simulation task I =============

M = 1_000_000
N = 100

plotEnsemble(M, N)
plt.savefig("./results/Result_Task_I.png")
plt.show()




