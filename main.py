import numpy as np
import matplotlib.pyplot as plt

rng = np.random.default_rng(3141)

class Link:
    def __init__(self, dim = 1):
        self.dim = dim

    def direction(self):
        R = rng.random()
        p = 1 / (2 * self.dim) # +/- for each dimension
        psum = 0

        # inverse tranform sampling (as in dice)
        for i in range(0, self.dim+1):
            psum+=p
            if R < psum:
                return i
            

l = Link()
ll = Link()
samples = [l.direction() for _ in range(10)]
samples2 = [ll.direction() for _ in range(10)]

# print(samples)
# print(samples2)

class RubberBand:
    def __init__(self, N, a=1):
        self.N = N # number of links
        self.a = a

        # sample links N times
        l = Link()
        self.links = np.array([l.direction() for _ in range(self.N)]) # bit string [0,1,1,0..]
        self.n = np.count_nonzero(self.links == 1)
        print(self.n)
        
        
    def total_length(self):
        """
        calculate total length of RubberBand
        """
        L = self.a * (2*self.n - self.N)

        return L

rb = RubberBand(10)
rb1 = RubberBand(10)
print(rb.links)
print(rb1.links)
print(rb.total_length()) # works!
print(rb1.total_length())

