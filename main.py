import numpy as np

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
    
    def sample_matrix(self, M, N, f=None, beta=1, a=1): # sample matrix of links, M = #(microstates)
        
        # unbiased sampling (Tasks I & II)
        if f is None:
            return rng.integers(0, 2, size=(M, N)) * 2 - 1
        
        # biased sampling (Task III)
        p_plus = 1 / (1 + np.exp(-2 * beta * f * a))
        #print(p_plus)

        r = rng.random((M,N))
        #print(r)
        #print(np.where(r < p_plus, 1, -1))

        return np.where(r < p_plus, 1, -1) # if r < p_+, r=+1, else r=-1
    
class RubberBand:
    """
    Using this class with for-loops is not fast (M=1e6).
    :class RubberBand: represents \emph{one} microstate.
    """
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

    def generate(self, f=None, beta=1):
        """
        generate an ensemble matrix shape (N,M)
        :rows: microstates
        :cols: links: s_i in {-1,1}
        """
        link = Link()

        # generate all microstates
        self.links = link.sample_matrix(self.M, self.N, f=f, beta=beta)

        # lengths of each RubberBand (sum over axis 1 == cols == links)
        self.lengths = self.a * np.sum(self.links, axis=1) # shape == (M,)

        # number of + links in each microstate
        self.n = np.count_nonzero(self.links==1, axis=1) # shape == (M,)

    def weights(self, f, beta = 1):

        weight = np.exp(beta * f * self.lengths)
        normed_weight = weight / np.sum(weight)
        effective_samples = 1 / np.sum(normed_weight ** 2)

        return {
            'w': weight,
            'w_normed': normed_weight,
            'mu_eff': effective_samples
        }

# # now p_plus = 0.83 gives almost only +1 elements (correct)
# f = 0.8
# l = Link()
# l.sample_matrix(5,5,f)



