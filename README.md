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
   - $\chi^2$ and multiplicity functions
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
(representing one RubberBand, [-1, -1, 1, -1, 1,...])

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

This class uses numpy vectorized methods to avoid python for-loops.


[CONTINUE HERE]

---
### Reweighting

### Biased Sampling
The probability for a link to point in the +-direction is
```math
p_+(f) = \frac{\omega_+}{\omega_+ + \omega_-} = \frac{1}{1 + e^{-2\beta fa}} = \frac{1}{2}(1+\tanh(\beta fa))
```

Sampling a matrix from this probability distribution means that links are more likely to point to the right when large positive force, and more likely to point left when large negative force(?)

Insert figure of tanh(f) function

```bash
np.where(random < p_+, 1, -1)
```
gives a matrix where elements are +1 if random < p_+ and -1 is random > p_+,
for continuous p_+(f) -> biased towards the direction of $f$!

Mean extension is then computed for a given ensemble generated with a specific bias given by f, i.e.,
```math
\langle L \rangle(f) = \frac{1}{M}\sum_{i=1}^M L_i(f)
```
we do
```bash
for f in forces do: 
   Generate (M,N) ensemble with biased sampling at f;
   Get length vector [...,L_i,...] from ensemble;
   Commpute <L>(f) = np.mean(L_i);
```
i.e. we generate M rubber bands (N links each), all generated at the same force f
each rubber band (row index $i\in[1, M]$) has length $L_i$.

---

## Results


<figure>
    <img src="./results/Result_Task_I.png"
         alt="">
  <figcaption>
    Figure X: Caption.
  </figcaption>
  
</figure>


<figure>
    <img src="./results/Result_Task_IIa.png"
         alt="">
  <figcaption>
    Figure X: Caption.
  </figcaption>
  
</figure>


<figure>
    <img src="./results/Result_Task_IIb.png"
         alt="">
  <figcaption>
    Figure X: Caption.
  </figcaption>
  
</figure>


<figure>
    <img src="./results/eff_samples_diagnosis.png"
         alt="">
  <figcaption>
    Figure X: Caption.
  </figcaption>
  
</figure>



<figure>
    <img src="./results/Mean_extension0_linfit.png"
         alt="">
  <figcaption>
    Figure X: Caption.
  </figcaption>
  
</figure>

Figure X shows that for large positive force $f$ the mean length of the M=5000 rubber bands goes to 100. This makes physical sense, since large force means links will tend to point to the right by the biased sampling, ultimately resulting in N=100 links pointing to the right which of course implies $L = \sum_i^Ns_i = 100$ (in the limit $f\rightarrow\infty \Rightarrow p_+\rightarrow 1$). Similarly for very negative forces.
<figure>
    <img src="./results/Mean_extension1_linfit.png"
         alt="">
  <figcaption>
    Figure X: Caption.
  </figcaption>
  
</figure>