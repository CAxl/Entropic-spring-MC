import numpy as np
import matplotlib.pyplot as plt

rng = np.random.default_rng(3141)

class Links:
    def __init__(self):
        pass

class RubberBand:
    def __init__(self, N, a=1):
        self.N = N # number of links
        self.a = a

        self.n = Links() # number of links in + direction
        
        
    def total_length(self):
        """
        calculate total length of RubberBand
        """
        L = self.a * (2*self.n - self.N)

        return L


