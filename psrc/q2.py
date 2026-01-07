import numpy as np
from scipy.special import comb
from scipy.stats import binom
from matplotlib import pyplot as plt
from typing import Literal


def Pk(k_, N_= 1000, mode_: Literal['unbias', 'bias'] = 'unbias'):
    return np.where((k_ >= N_) & (np.mod(k_, 2) == N_ % 2), binom.pmf((N_+k_)//2, k_, 0.5 if mode_ == 'unbias' else 0.9) , 0)

def plot(mode_: Literal['unbias', 'bias']):
    arr_k = np.arange(10001) if mode_ == 'bias' else np.arange(1000, 10000001)
    arr_P = Pk(arr_k, mode_ = mode_)
    fig, ax = plt.subplots(1, 1, figsize = (8, 6))
    ax.semilogx()
    ax.plot(arr_k, arr_P, 'b-' if mode_ == 'unbias' else 'r-', 
            label = mode_, alpha = 0.7)
    
    ax.legend(loc = 'upper right')
    ax.set_xlabel('$k$'); ax.set_ylabel("$P_k$")
    fig.savefig(f'../figures/q2.{mode_}.png', dpi = 300, bbox_inches = 'tight')


if __name__ == '__main__':
    plot('unbias'); plot('bias')
    
    