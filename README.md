# Entropic Spring — Rediscover Hooke’s Law with Monte Carlo

## 1. Introduction
Welcome to my **Applied Computational Physics project**:  
*Entropic Spring – Rediscover Hooke’s Law with Monte Carlo.*

This project consists of a simple one-dimensional simulation of a rubber band using Monte Carlo methods.
This includes exploration of microstates, entropy, reweighting, and direct sampling — and shows how Hooke’s law emerges from statistical physics.

---

## :clip_board: What's in this repo
- `docs/`
   - Assignment document and delivarables
   - Requirements.txt - minimal dependencies
- `results/`
   - Results for task I-III
- `main.py`
   - contains the main computational core of this project
   - classes: `Link`, `RubberBand`, `Ensamble`
- `analysis.py`
   - Contains helper functions for analyses:
   - plotting functions
   - Theoretical distribution functions
   - $\chi^2$ and theoretical mean extension functions
- `task1.py`
   - Initialization and plotting for Task I
- `task2.py`
   - Initialization and plotting for Task II
- `task3.py`
   - Initialization and plotting for Task III


---

## 🚀 Getting started
Quick commands:

```bash
# create & activate a virtual env
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate

# install dependencies
pip install -r Requirements.txt

# run e.g. the task1 script
python task1.py

```

---
## 2. Physical Background

### Model
This project implements a simple statistical model of a one-dimensional rubber band. The model consists of $N$ links that can point either left of right. 

#### Rubber band geometry
Each link has a length $a$ and an orientation
```math
s_i\in\{\pm1\}.
```
The total extension of the rubber band is
```math
L = a\sum_{i=1}^Ns_i
```
If $n$ links point in the positive direction,
```math
L = a(2n-N).
```

#### Number of microstates
The number of microstates corresponding to a given extension is
```math
\Omega(N,n) = \binom{N}{n}.
```
The ubiased probability distribution therefore becomes
```math
P(L) = \frac{\Omega(N,n)}{2^N}.
```

#### Entropy and force
From thermodynamics the relationship between entropy, $S$, and force, $f$, is given by
```math
f = -T\left(\frac{\partial S}{\partial L}\right)_E,
```
at fixed internal energy $E$. Using the entropy 
```math
S = k_B\ln\Omega,
```
one can show (Using Stirling's approximation for logarithms) that
```math
\boxed{f = \frac{k_B T}{Na^2}L = kx} \quad \text{Hooke's Law}.
```
By sampling rubber bands with weighted extensions, we will extract the spring constant $k = k_BT/(Na^2)$. 

---

## 3. Code structure and Implementation

### Core classes (main.py)

#### `Link`

Represents **a single link** in the rubber band. 

What it does:
- sampling link orientations
- generates vectors or matrices of links
- (optional) biased sampling for Task III

Example implementation:
```bash
  def sample_N(self, N): # sample vector of links
      return rng.integers(0, 2, size=N) * 2 - 1
```
(representing one RubberBand, e.g. [-1, -1, 1, -1, 1,...])

#### `RubberBand`
Represents a **single microstate** (rubber band).

Stores:
- link orientations ($N$-long list of $\pm1$).
- number of links, $N$.
- link length, $a$.

Key methods:
- `total_length()` - computes $L$ as the sum of link orientations.
- `n_pos()` - computes number of links in the positive (+1) direction.
- `weight()` - computes the associated Boltzman weight ($\exp(\beta f L)$).

This class is not used for the analysis but functions as a schematic of the physical system. For computing we instead use the `Ensemble` class (see below), which generates several rubber bands (link orientation lists) using `numpy`. This is due to the computational cost of generating e.g. $M=10^6$ RubberBand objects using for-loops. 

#### `Ensemble`
Represents a **collection of rubber band microstates**. 

This class uses numpy vectorized methods to avoid slow python for-loops.

Main responsibilities:
- generating ensembles: (M,N) matrices with $M$ rows (rubber bands), with $N$ columns (link orientations)
- computing lengths of each rubber band
- computing reweighting factors

Important methods:
- `generate()` - generates (M,N) matrix using `Link` $\rightarrow$ `sample_matrix(M,N)`; computes lengths of all rubber bands (rows) $L = [L_0,...,L_M]$; computes number of links, $n$, with orientation +1.
- `weights()` - computes Boltzmann weights, $w_i$, $\tilde{w}_i$, $\mu_{eff}$ (more about this later).

### Analysis tools (`analysis.py`)
Contains reusable analysis functions:
- theoretical probability distributions
- $\chi^2$ function for evaluating goodness of sampling
- plotting utilities
- theoretical mean extension, $\langle L\rangle_{th}(f)$

Analysis tools are used in `task1.py`-`task3.py` where specific results are generated.

---
## 4. Simulation Taks

### Task I - Unbiased ensemble
**Goal:** Validate the Monte Carlo sampling by comparing unbiased sampling of link orientations against the theoretical probability distribution
```math
P(L) = \frac{\Omega(N,n)}{2^N}.
```
This was done by using `Ensemble` with `sample_matrix()`, generating a (M,N) matrix with randomized elements $s_i\in\{\pm1\}$ according to:
```bash
matrix = rng.integers(0, 2, size=(M, N)) * 2 - 1
```
Each of $M$ lengths were then calculated and plotted as a histogram, see Figure (1) top panel. The theoretical distribution was plotted (orange) in the same figure. The goodness of the sample was measured to be $\chi^2$/ndf = 0.785, where
```math
\chi^2 = \sum_{i=1}^N\frac{(L_{MC} - L_{th})^2}{L_{th}},
```
and 'ndf' is the number of degrees of freedom. 

The ratio of the Monte Carlo sampling and the theoretical solution can be seen in Figure (1), bottom panel.

<figure>
    <img src="./results/Result_Task_I.png"
         alt="">
  <figcaption>
    Figure 1: Top panel: Monte Carlo sampled histogram (blue) of unbiased leangths, overlaid with the theoretical probability distribution. Bottom panel: Ratio of MC sample to the exact solution.
  </figcaption>
  
</figure>

We clearly see that the Monte Carlo sampling matches the theoretical distribution, with ratio $\sim1$ in $L\in[-25,25]$, and $\chi^2$/ndf $=0.785 \approx 1$. Deviations appear only at the tails where statistics are limited.

---

### Taks II - Reweighing
#### Idea

Instead of resampling the rubber bands, we represent a force by *reweighing* the rubber bands using a Boltzmann distribution
```math
w = e^{\beta f L}.
```
This allows the same ensemble to represent systems under different forces $f$.

#### Implementation
Weights are computed in the `Ensemble.weights()` method:
```bash
    def weights(self, f, beta = 1):

        weight = np.exp(beta * f * self.lengths)
        normed_weight = weight / np.sum(weight)
        effective_samples = 1 / np.sum(normed_weight ** 2)

        return {
            'w': weight,
            'w_normed': normed_weight,
            'mu_eff': effective_samples
        }
```
The same histogram as in Task I is then recreated using weighted samples for three values of $f\in\{0.01, 0.05, 0.1\}$, see Figure (2). The sampled histograms are constructed using a helper function `plot_reweighted()` in `analysis.py`, which inserts the normed weights
```math
\tilde{w}_i = \frac{w_i}{\sum_j w_j},
```
as a parameter in `np.histogram()`:
```bash
weights = ensemble.weights(f)["w_normed"]
P_mc, edges = np.histogram(L, bins=bins, weights=weights)
```
---

#### Results
The result for small positive forces is shown in Figure (2), where we see that the rubber bands tend to have larger lengths for small positive forces, i.e., they are physically extended. The theoretical reweighted distributions are again overlaid and agreement is good.

<figure>
    <img src="./results/Result_Task_IIa.png"
         alt="">
  <figcaption>
    Figure 2: Top panel: Monte Carlo sampled histograms (blue) of unbiased, reweighted lengths, overlaid with the theoretical probability distributions. Bottom panel: Ratio of MC sample to the exact solution.
  </figcaption>
  
</figure>


#### Large forces - why reweighting fails
For larger forces the reweighting procedure begins to fail, as seen in Figure (3). The sampled deviations deviate significantly from the theoretical prediction.

This probably occurs because the original ensemble is generated from the **unbiased distribution** where link orientations are equally likely. When a force $f$ is applied, the Boltzmann factor
```math
w = e^{\beta f L}
```
strongly favors configurations with large L. The reweighting procedure therefore assigns very large weights to a very small number of rare configurations, which is indicated by the purple histogram in the top panel of Figure (3). 



<figure>
    <img src="./results/Result_Task_IIb.png"
         alt="">
  <figcaption>
    Figure 3: Shows the reweighted length-histogram for larger forces $f$.
  </figcaption>
  
</figure>

#### Effective sample size as a diagnostic

To diagnose the large $f$ problem we compute the **effective sample size**
```math
\mu_{eff} = \frac{1}{\sum_i\tilde{w}_i^2},
```
where $\tilde{w}_i$ are the normalized weights
```math
\tilde{w}_i = \frac{w_i}{\sum_j w_j}.
```
Figure (4) shows the ratio $\mu_{eff}/M$ as a function of the applied force. For small forces the ratio is approximately unity, indicating that all weights are roughly equal. However, as $|f|$ increases the ration drops rapidly, by several orders of magnitude. 

This confirms that for large forces only a tiny fraction of configurations dominate the weighted averages. 

<figure>
    <img src="./results/eff_samples_diagnosis.png"
         alt="">
  <figcaption>
    Figure 4: Shows the effective sample size divided by number of rubber bands, as a function of the force. 
  </figcaption>
  
</figure>

---

### Task III - Biased Sampling
Instead of reweuighting, configurations are sampled directly from the ***biased distribution***
```math
p_+(f) = \frac{w_+}{w_+ + w_-} = \frac{1}{1 + e^{-2\beta fa}} = \frac{1}{2}(1+\tanh(\beta fa)).
```
Each link is thus generated independently with probability $p_+(f)$ of facing right.

---
#### Implementation
This probability was implemented directly into `Link.sample_matrix(M,N,f)` according to:
```bash
    def sample_matrix(self, M, N, f=None, beta=1, a=1): # sample matrix of links, M = #(microstates)
        
        # unbiased sampling (Tasks I & II)
        if f is None:
            return rng.integers(0, 2, size=(M, N)) * 2 - 1
        
        # biased sampling (Task III) (f = infty => p_plus = 1)
        p_plus = 1 / (1 + np.exp(-2 * beta * f * a))

        r = rng.random((M,N))

        return np.where(r < p_plus, 1, -1) # if r < p_+, r=+1, else r=-1
```
Such that for large positive forces $f$, the probability of a link having value $+1$ increases, and vice versa.

---

#### Observable
The mean extension 
```math
\langle L \rangle(f) = \frac{1}{M}\sum_{i=1}^M L_i(f),
```
is then computed for an `Ensemble` object (M=5000 rubber bands) at one specific force. The mean extension was computed for a `linspace` of forces:
```bash
for f in forces do: 
   Generate (M,N) ensemble with biased sampling at f;
   Get length vector [...,L_i,...] from ensemble;
   Commpute <L>(f) = np.mean(L_i);
```
---
#### Results and discussion
The resulting distribution $\langle L\rangle(f)$ is shown in Figure (5).

<figure>
    <img src="./results/Mean_extension0_linfit.png"
         alt="">
  <figcaption>
    Figure 5: Caption.
  </figcaption>
  
</figure>

Figure X shows that for large positive force $f$ the mean length of the M=5000 rubber bands goes to 100. This makes physical sense, since large force means links will tend to point to the right by the biased sampling, ultimately resulting in N=100 links pointing to the right which of course implies $L = \sum_i^Ns_i = 100$ (in the limit $f\rightarrow\infty \Rightarrow p_+\rightarrow 1$). Similarly for very negative forces. This gives the typical $\tanh(f)$ distribution expected for Ising-like systems, see Figure (6).
<figure>
    <img src="./results/Mean_extension1_linfit.png"
         alt="">
  <figcaption>
    Figure 6: Caption.
  </figcaption>
  
</figure>

By fitting the mean extension versus $f$ in the linear regime, we extract the linear coefficient $m$ for Hooke's law:
```math
\langle L\rangle(f) = mf = \frac{1}{k}f \quad\Leftrightarrow\quad f = kL = \frac{k_BT}{Na^2}L.
```
Using $\beta = k_BT = 1$, $a=1$, and $N=100$ links, we find
```math
\boxed{k_{th} = \frac{k_BT}{Na^2} = 0.01}\\
\boxed{k_{MC} = 1/m = 0.01029}
```
which gives a good approximation for Hooke's law in the linear regime. 

It is also evident from Figure (6) that Hooke's law breaks down for large $|f|$. In this model it is simply not the case that the link length $a$ increases as a function of $f$ and we therefore reach a maximum length. In a more realistic model where the link length is also a function of $f$, we would not see this flattening. However, realistically, Hooke's law would break down due to tensile forces overcoming the relaxation of the rubber band material.

Due to time constraints, I did not have time to implement the shaded $\sigma^2$ region as asked, and I did not have time to plot the probability distribution for large $f$. However, the probability would indicate the same behavior discussed above, reaching unity for large $f$.


