# Entropic Spring — Rediscover Hooke’s Law with Monte Carlo

Welcome to my **Applied Computational Physics project**:  
*Entropic Spring – Rediscover Hooke’s Law with Monte Carlo.*

This project consists of a simple one-dimensional simulation of a rubber band using Monte Carlo methods.
This includes exploration of microstates, entropy, reweighting, and direct sampling — and show how Hooke’s law emerges from statistical physics.

---

## What's in this repo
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
```bash
pip install requirements.txt
```

---
## Background

### Model
If $N$ is the total number of links, and $n$ is the number of links with value $s_i = +1$, then the total length of the chain can be written

```math
 L = a\times n - a\times (N - n) = a(2n-N).
```
But also, with $s_i\in\{\pm1\}$, we must have
```math
L = a\sum_i s_i,
``` 
so that
```math
\boxed{(2n-N) = \sum_is_i.}
```

### Reweighting

### Biased Sampling
The probability for a link to point in the +-direction is
```math
p_+(f) = \frac{\omega_+}{\omega_+ + \omega_-} = \frac{1}{1 + e^{-2\beta fa}} = \frac{1}{2}(1+\tanh(\beta fa))
```

---

## Results
