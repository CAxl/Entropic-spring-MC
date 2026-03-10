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
        self.lengths = None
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


def P_theory(L, N):
    n = int((L + N)) // 2
    return comb(N, n) / 2**N

def chi2_ndf(counts, P_theo, M):
    chi2 = 0
    ndf = 0

    for mc, th in zip(counts, P_theo):
        expected = M * th

        if expected > 5:  # avoid empty bins
            chi2 += (mc - expected)**2 / expected
            ndf += 1

    ndf -= 1 # normalization

    return chi2 / ndf

def plotEnsemble(M,N, theory = True):
    ens = Ensemble(M, N)
    ens.generate()

    L = ens.lengths # lengths
    bins = np.arange(-N-1, N+2, 2)

    # histogram counts
    counts, edges = np.histogram(L, bins=bins)

    # probabilities
    P_mc = counts / M  # M == number of microsatets

    L_center_vals = (edges[:-1] + edges[1:]) / 2

    # compute theoretical distribution
    if theory:
        P_theo = []
        for l in L_center_vals:
            P_theo.append(P_theory(l, N))
        P_theo = np.array(P_theo)
    
    # chi2 test
    chi2 = chi2_ndf(counts, P_theo, M)
    print("chi2/ndf = ", chi2)

    # ratio MC / exact
    ratio = P_mc / P_theo

    # plotting
    fig, (ax1, ax2) = plt.subplots(2,1, sharex=True)

    ax1.step(L_center_vals, P_mc, where='mid', label="Monte Carlo")
    ax1.plot(L_center_vals, P_theo, label="Exact solution")

    ax1.set_ylabel("P(L)")
    ax1.legend()
    ax1.text(0.025, 0.85, rf"$\chi^2/\mathrm{{ndf}} = {chi2:.3f}$", transform=ax1.transAxes)

    ax2.step(L_center_vals, ratio)
    ax2.set_ylim(0.8, 1.2)
    ax2.axhline(1, color="black", ls="-.", alpha=0.9)
    ax2.set_ylabel("Ratio MC/Exact")
    ax2.set_xlabel("L")

    plt.tight_layout()


# Simulation task I
plotEnsemble(1_000_000, 100)
plt.savefig("./results/Result_Task_I.png")
plt.show()


