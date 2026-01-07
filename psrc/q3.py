import numpy as np
from matplotlib import pyplot as plt


def K1(xp_, X_ = 147, A_ = np.exp(0.15)):
    temp_ = np.power(A_, X_ - xp_ + 1)
    return (1-temp_) / (temp_ - np.power(A_, X_+1))

def plotK1():
    fig_, ax_ = plt.subplots(1, 1, figsize = (8, 6))
    ax_.set_xlabel("$x_p$"); ax_.set_ylabel("$K_1$")
    xp = np.arange(1, 148); arr_K1 = K1(xp)
    ax_.plot(xp, arr_K1, 'r-', alpha = 0.75); ax_.semilogy()
    fig_.savefig('../figures/q3.png', dpi=300, bbox_inches='tight')


if __name__ == '__main__':
    plotK1()
