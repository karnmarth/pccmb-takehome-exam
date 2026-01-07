import numpy as np
from matplotlib import pyplot as plt


class ChemiSpace:
    def __init__(self, m=7, n=7, figsize=(12, 9)):
        self.xy = set()
        self.m, self.n = m, n
        self.fig, self.ax = plt.subplots(1, 1, figsize=figsize)
        self.ax.set_xlabel('$N_L$'); self.ax.set_ylabel('$N_{L_4}$')
        self.ax.tick_params(axis='both', which='both', direction='out', length=4, width=1.0)

    def _arrowprops(self):
        # 只统一样式，不改变你的箭头逻辑
        return dict(
            arrowstyle='->',
            lw=1.6,
            color='green',
            shrinkA=6, shrinkB=6,
            mutation_scale=12
        )

    def arrow(self, x1, y1, x2, y2, delta):
        self.ax.annotate(
            "",xytext=(x1, y1), xy=(x2, y2),
            arrowprops=self._arrowprops(),
            zorder=2,
        )
        self.xy.add((x1, int(y1 - delta)))
        self.xy.add((x2, int(y2 - delta)))

    def react_arrow(self, x1, y1, x2, y2, delta=0.05):
        self.arrow(x1, y1 + delta, x2, y2 + delta, delta)
        self.arrow(2 * x1 - x2, 2 * y1 - y2 + delta, x1, y1 + delta, delta)

    def label_once(self, x1, y1, x2, y2, text, offset=0.48, fontsize=11):
        dx, dy = (x2 - x1), (y2 - y1)
        L = (dx * dx + dy * dy) ** 0.5
        if L == 0:
            return
        nx, ny = (-dy / L, dx / L)
        mx, my = (x1 + x2) / 2.0, (y1 + y2) / 2.0
        tx, ty = mx + offset * nx, my + offset * ny
        self.ax.text(
            tx, ty, text,
            fontsize=fontsize,
            ha='center', va='center',
            color='black',
            zorder=3
        )

    def label_edge(self, x1, y1, x2, y2, text1, text2 = '', offset=0.48, offset2 = 0.48, fontsize=11):
        self.label_once(x1, y1, x2, y2, text1, offset, fontsize)
        self.label_once(x2, y2, x1, y1, text2, offset2, fontsize)

    def paint(self):
        m, n = self.m, self.n
        self.react_arrow(m, n, m - 4, n + 1, -0.05)  # k2: 4L -> L4
        self.react_arrow(m, n, m + 4, n - 1)  # k3: L4 -> 4L
        self.react_arrow(m, n, m + 1, n, -0.05)      # k1
        self.react_arrow(m, n, m - 1, n)      # gamma1
        self.ax.set_xticks([m - 4, m - 1, m, m + 1, m + 4],
                           [r'$m-4$', r'$m-1$', r'$m$', r'$m+1$', r'$m+4$'])
        self.ax.set_yticks([n - 1, n, n + 1],
                           [r'$n-1$', r'$n$', r'$n+1$'])

        points = np.array(list(self.xy))
        self.ax.scatter(
            points[:, 0], points[:, 1],
            s=200, color='blue', alpha=0.7,
            edgecolors='white', linewidths=1.0,
            zorder=4
        )

        self.label_edge(m, n, m - 4, n + 1, '$k_2m(m-1)(m-2)(m-3)$', '$k_3 (n+1)$', offset=0.22, offset2=0.18)
        self.label_edge(m, n, m + 4, n - 1, '$k_3 n$', '$k_2(m+4)(m+3)(m+2)(m+1)$', offset=0.18, offset2=0.22)
        self.label_edge(m, n, m - 1, n, '$k_1$', '$\\gamma_1 m$', offset=0.10, offset2=0.1)
        self.label_edge(m, n, m + 1, n, '$\\gamma_1(m+1)$', '$k_1$', offset=0.10, offset2=0.1)

        self.fig.savefig('../figures/q4.chemispace.png', dpi=300, bbox_inches='tight')


def gillespie_plot(t_measure):
    with open('../data/q4.dat') as f:
        data = [list(map(float, _.split())) for _ in f.readlines()]
    
    data = np.array(data)
    measure_index = np.searchsorted(data[:, 0], t_measure, 'left')
    plot_m, plot_n = data[measure_index, 1], data[measure_index, 2]
    fig, ax = plt.subplots(1, 1, figsize = (8, 6))
    ax.set_xlabel('time [$\\text{min}$]')
    ax.set_ylabel('number of molecules')
    ax.plot(t_measure, plot_m, 'b-', alpha = 0.7, label = '$\\text{L}$')
    ax.plot(t_measure, plot_n, 'r-', alpha = 0.7, label = '$\\text{L}_4$')
    ax.grid(True); ax.legend(); fig.tight_layout()
    fig.savefig('../figures/q4.gillespie.png', dpi=300, bbox_inches='tight')

if __name__ == '__main__':
    chemispace = ChemiSpace()
    chemispace.paint()
    gillespie_plot(np.arange(0, 101, 1))
