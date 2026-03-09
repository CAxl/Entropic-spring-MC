import numpy as np
import matplotlib.pyplot as plt
import time

import main


print("testing Link:")
l = main.Link()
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

print("Testing RubberBand: ")
rb = main.RubberBand(10)
rb1 = main.RubberBand(10)
print(rb.links)
print(rb1.links)
print(rb.total_length()) # works!
print(rb1.total_length())

print()
