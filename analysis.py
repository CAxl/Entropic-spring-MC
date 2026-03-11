import numpy as np
import matplotlib.pyplot as plt
from math import comb

import main


# ===================== General helpers ======================

def Omega(N,n):
    return comb(N, n)

def P_theory(L, N):
    """
    Theoretical P(L) taks I:
    :Omega = binom{N,n}
    :P(L) = Omega / 2^N
    """
    n = int((L + N)) // 2
    return Omega(N, n) / 2**N

def chi2_ndf(counts, P_theo, M):
    """
    chi2/ndf function
    :param: counts - mc samples
    :param: P_theo - theoretical probability distribution
    :param: M - number of mc samples (number of microstates)
    """
    chi2 = 0
    ndf = 0

    for mc, th in zip(counts, P_theo):
        expected = M * th

        if expected > 5:  # avoid empty bins
            chi2 += (mc - expected)**2 / expected
            ndf += 1

    ndf -= 1 # normalization

    return chi2 / ndf

def P_f_theory(L_vals, N, f, beta=1):

    weights = []

    for L in L_vals:
        n = int((L + N)) // 2

        weights.append(Omega(N,n) * np.exp(beta*f*L))

    weights = np.array(weights)

    Z = np.sum(weights)

    return weights / Z


# ===================== TASK I helpers =======================

def plotEnsemble(M,N, theory = True):
    ens = main.Ensemble(M, N)
    ens.generate()

    L = ens.lengths # lengths
    bins = np.arange(-N-1, N+2, 2)

    # histogram counts
    counts, edges = np.histogram(L, bins=bins)

    L_center_vals = (edges[:-1] + edges[1:]) / 2
    
    # ----------- probabilities -------------
    P_mc = counts / M  # M == number of microsatets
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

    # --------- plotting -----------
    fig, (ax1, ax2) = plt.subplots(2,1, sharex=True)

    ax1.step(L_center_vals, P_mc, where='mid', label="Monte Carlo")
    ax1.plot(L_center_vals, P_theo, label="Exact solution")

    ax1.set_ylabel("P(L)")
    ax1.legend()
    ax1.text(0.025, 0.85, rf"$\chi^2/\mathrm{{ndf}} = {chi2:.3f}$", transform=ax1.transAxes)

    ax2.step(L_center_vals, ratio)
    ax2.set_ylim(0.8, 1.2)
    ax2.axhline(1, color="black", ls="-.", alpha=0.8)
    ax2.set_ylabel("Ratio MC/Exact")
    ax2.set_xlabel("L")

    plt.tight_layout()


# ===================== TASK II helpers =======================

def plot_reweighted(ens, f, ax1, ax2):

    N = ens.N
    L = ens.lengths
    bins = np.arange(-N-1, N+2, 2)

    weights = ens.weights(f)["w_normed"]

    # ----------- probabilities ------------
    P_mc, edges = np.histogram(L, bins=bins, weights=weights)

    # calculate center of bin with length L
    L_centers = (edges[:-1] + edges[1:]) / 2 
    P_theo = P_f_theory(L_centers, N, f)

    # ratio MC / exact
    ratio = P_mc / P_theo

    # ----------- Plotting ------------
    ax1.step(L_centers, P_mc, where='mid', label=f"MC reweighed f={f}")
    ax1.plot(L_centers, P_theo, label="Exact solution")
    
    ax2.step(L_centers, ratio, label=f"f={f}")


# ===================== TASK III helpers =======================

def mean_extension_th(ens, f, beta=1):
    N = ens.N
    a = ens.a

    return N * a * np.tanh(beta * f * a)





