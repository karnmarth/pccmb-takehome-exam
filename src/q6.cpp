#include <vector>
using std::vector;
#include <functional>
using std::function;
#include <random>
using std::mt19937_64, std::random_device, std::uniform_real_distribution;
#include <cmath>
using std::log;
#include <algorithm>
using std::swap, std::fill;
#include <fstream>
using std::ofstream;

#define MYSEED 998244353


struct MonteCarlo {
    vector<vector<int>> states;
    mt19937_64 gen;
    uniform_real_distribution<double> uni_dist{0.0, 1.0};
    std::uniform_int_distribution<int> uni_int{0, 9};
    double energy;
    int energy_decrease = 0, steps = 0;

    MonteCarlo(double energy_, unsigned seed_ = random_device{}()):
        gen(seed_), energy(energy_) {
        for (size_t j = 0; j < 9; j++) {
            states.push_back(vector<int>(9-j, 0));
        }
    }

    void onestep() {
        int j = 0, k = 0;
        while (j == k) {
            j = uni_int(gen); k = uni_int(gen);
        }
        if (j > k) {
            swap(j, k);
        }
        double dE = (2 * states[j][k-j-1] - 1) * energy * (k == j + 4 ? 1 : -1);
        if (dE < 0 || dE < -log(uni_dist(gen))) {
            states[j][k-j-1] = 1 - states[j][k-j-1];
            energy_decrease += (dE < 0 ? 1 : -1);
        }
        steps ++;
    };

    void refresh() {
        for (auto& row : states) {
            fill(row.begin(), row.end(), 0);
        }
        energy_decrease = 0; steps = 0;
    }

    void run(int N_traj, function<void(int &)> callback = nullptr) {
        for (int _ = 0; _ < N_traj; _++) {
            while (energy_decrease != 6) {
                onestep();
            }
            callback(steps);
            refresh();
        }
    }
};

int main() {
    constexpr int N_traj = 100;
    vector<double> energies = {1.25, 1.5, 1.75, 2, 2.25, 2.5};
    MonteCarlo mc(0, MYSEED);
    ofstream fout("../data/q6.dat");
    for (auto energy : energies) {
        fout << energy << ' ';
        mc.energy = energy;
        mc.run(N_traj, [&](int &x) {
            fout << x << ' ';
        });
        fout << '\n';
    }
    fout.close();
    return 0;
}
