import matplotlib.pyplot as plt

from analysis import plot_reweighted

# ============= Task 2 =============

M = 1_000_000
N = 100

forces = [0.01, 0.05, 0.1]

for f in forces:
    plot_reweighted(M,N,f, theory=False)
    

plt.show()

# f = 1
# plot_reweighted(M,N,f)
# plt.show()
