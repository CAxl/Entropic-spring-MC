import numpy as np
import matplotlib.pyplot as plt
import time

rng = np.random.default_rng(3141)

class Link:
    def __init__(self, dim = 1):
        self.dim = dim # for later...

    def sample(self):
        if rng.random() < 0.5:
            return 1
        else:
            return -1

    def sample_N(self, N):
        """
        sample N directions: +1 or -1
        """
        return rng.integers(0, 2, size=N) * 2 - 1
    
print("testing Link:")
l = Link()
N = 1_000_000

# single sample with loop
timer0 = time.perf_counter()
mu = np.array([l.sample() for _ in range(N)])
timer1 = time.perf_counter()
dt = timer1 - timer0

# sample_N
timer2 = time.perf_counter()
nu = l.sample_N(N)
timer3 = time.perf_counter()
dt_fast = timer3 - timer2

print("loop time: ", dt)
print("numpy time: ", dt_fast)

print(f"speed up: {dt / dt_fast:.2f} times faster")

print()

class RubberBand:
    def __init__(self, N, a=1):
        self.N = N # number of links
        self.a = a

        # sample links N times
        l = Link()
        self.links = l.sample_N(self.N) # defines one microstate
        self.n = np.count_nonzero(self.links == 1) # n = links in pos. dir.
        print("number of links in pos dir: ", self.n)
        
    def total_length(self):
        """
        calculate total length of RubberBand
        use explicit +/- logic L = a*sum(s_i)
        """
        L = self.a * np.sum(self.links)

        return L

print("Testing RubberBand: ")
rb = RubberBand(10)
rb1 = RubberBand(10)
print(rb.links)
print(rb1.links)
print(rb.total_length()) # works!
print(rb1.total_length())

print()

