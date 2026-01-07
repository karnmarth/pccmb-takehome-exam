import numpy as np
from matplotlib import pyplot as plt


def plot_steps():
    with open('../data/q6.dat', 'r') as f:
        data = [list(map(float, _.split())) for _ in f.readlines() if _ != '']
    
    data = np.array(data)
    energies = data[:, 0]
    steps = data[:, 1:].astype(np.int32)
    ave_steps = np.mean(steps, axis = 1)
    log_std = np.std(np.log(steps), axis = 1)
    fig, ax = plt.subplots(1, 1, figsize = (8, 6))
    ax.set_xlabel('$E/k_BT$'); ax.set_ylabel("$n$ (number of steps)")
    ax.plot(energies, ave_steps, marker = 'o', color = 'r', linestyle = '--', label = 'average of n')
    ax.fill_between(energies, ave_steps * np.exp(-log_std), ave_steps * np.exp(log_std), color = 'b', alpha = 0.5, label = 'std error of log(n)')
    ax.set_xticks(energies)
    ax.grid(True)
    ax.semilogy()
    ax.legend()
    fig.savefig('../figures/q6.png', dpi=300, bbox_inches='tight')


if __name__ == '__main__':
    plot_steps()
