import numpy as np
import matplotlib.pyplot as plt
import time
from math import comb

rng = np.random.default_rng(3141)

class Link:
    def __init__(self, dim = 1):
        self.dim = dim # for later...

    def sample(self):
        if rng.random() < 0.5:
            return 1
        else:
            return -1

    def sample_N(self, N): # sample vector of links
        return rng.integers(0, 2, size=N) * 2 - 1
    
    def sample_matrix(self, M, N): # sample matrix of links
        return rng.integers(0, 2, size=(M, N)) * 2 - 1
    
class RubberBand:
    def __init__(self, links, a=1):
        self.links = links
        self.N = len(links) # number of links
        self.a = a

    def n_pos(self):
        return np.count_nonzero(self.links == 1)
        
    def total_length(self):
        return self.a * np.sum(self.links)
    
    def weight(self, force, beta):
        return np.exp(beta * force * self.total_length())


class Ensemble:
    def __init__(self, M, N, a = 1):
        self.M = M # number of microstates (rows)
        self.N = N # number of links (cols)
        self.a = a

        self.links = None
        self.lenghts = None
        self.n = None

    def generate(self):
        """
        generate an ensemble matrix shape (N,M)
        :rows: microstates
        :cols: links: s_i in {-1,1}
        """
        link = Link()

        # generate all microstates
        self.links = link.sample_matrix(self.M, self.N)

        # lengths of each RubberBand (sum over axis 1 == cols == links)
        self.lengths = self.a * np.sum(self.links, axis=1)

        # number of + links in each microstate
        self.n = np.count_nonzero(self.links==1, axis=1)

    def Omega(self, n):
        return comb(self.N, n)


M = 100_000
N = 100

ens = Ensemble(M,N)
ens.generate()
print(ens.links)

L = ens.lengths
n = ens.n

print("n's = ", n)
Omegas = []
for i in n:
    Omegas.append(n[i])


L_vals = np.arange(-N, N+1, 2)

P_theory = []

for i in L_vals:

    n = (i + N) // 2

    omega = comb(N, n)

    P_theory.append(omega / 2**N)

P_theory = np.array(P_theory)

plt.plot(L_vals, P_theory)

bins = np.arange(-N-1, N+2, 2)


plt.hist(L, bins=bins, density=True, histtype='step')
plt.xlabel("L")
plt.ylabel("P(L)")
plt.show()



