#include <vector>
using std::vector;
#include <functional>
using std::function;
#include <random>
using std::mt19937, std::random_device, std::uniform_real_distribution;
#include <cmath>
using std::log;
#include <numeric>
using std::accumulate;
#include <utility>  //std::move
#include <fstream>
using std::ofstream;

#define MYSEED 998244353

/**
 * @brief reaction structure
 */
struct Reaction {
    function<double(const vector<int>&)> rate;  /**< compute propensity a_mu */
    function<void(vector<int>&)> update;        /**< apply state change for this reaction */
};

/**
 * @brief Gillespie simulator struct
 */
struct Simulator {
    vector<int> state;                           /**< numbers of each kind of molecules */
    vector<Reaction> reactions;                  /**< list of reactions */
    mt19937 gen;                                 /**< pesudo-random generator */
    uniform_real_distribution<double> uni_dist;  /**< uniform real distribution */
    double time;                                 /**< record the reaction time */

    /**
     * @param initial_state : initial molecule numbers
     * @param reactions     : list of reactions
     * @param seed          : RNG seed (optional)
     */
    Simulator(vector<int> initial_state,
              vector<Reaction> reactions,
              unsigned seed = random_device{}())
        : state(std::move(initial_state)),
          reactions(std::move(reactions)),
          gen(seed),
          uni_dist(0.0, 1.0),
          time(0.0){
          }

    /**
     * @brief perform one gillespie step
     */
    void step() {
        vector<double> propensities(reactions.size());
        for (size_t i = 0; i < reactions.size(); ++i) {
            propensities[i] = reactions[i].rate(state);
        }

        double a0 = accumulate(propensities.begin(), 
        propensities.end(), 0.0);  // sum of a_mu

        double r1 = uni_dist(gen);
        time -= log(r1) / a0;

        double r2 = uni_dist(gen) * a0;
        double cumulative = 0.0;
        size_t mu = 0;
        for (; mu < propensities.size(); ++mu) {
            cumulative += propensities[mu];
            if (r2 < cumulative) break;
        }

        reactions[mu].update(state);
    }

    /**
     * @brief run total gillespie process
     * @param Tmax simulation time
     * @param callback: optional recorder
     */
    void run(double Tmax,
             function<void(double&, const vector<int>&)> callback = nullptr) {
        while (time < Tmax) {
            step();
            if (callback) {
                callback(time, state);
            }
        }
    }

    /**
     * @brief refresh the struct
     * @param new_state new initial state
     */
    void refresh(vector<int> new_state) {
        time = 0.0;
        state = std::move(new_state);
    }
};

vector<Reaction> get_reactions(const double& g1, const double& k1, const double& k2, const double& k3) {
    vector<Reaction> reactions;
    reactions.push_back({
    [g1](const vector<int>& state) {
            return g1 * state[0];
        },
        [](vector<int>& state) {
            state[0]--;
        }
    });
    reactions.push_back({
    [k1](const vector<int>& state) {
        return k1;
    },
    [](vector<int>& state) {
        state[0]++;
    }
    });
    reactions.push_back({
        [k2](const vector<int>& state) {
            if (state[0] <= 3) {
                return 0.0;
            }
            else {
                return k2 * state[0] * (state[0]-1) * (state[0]-2) * (state[0]-3);
            }   
        },
        [](vector<int>& state) {
            state[0] -= 4; state[1]++;
        }
    });
    reactions.push_back({
        [k3](const vector<int>& state) {
            return k3 * state[1];
        },
        [](vector<int>& state) {
            state[1]--; state[0] += 4;
        }
    });
    return reactions;
}

int main() {
    const double g1 = 10.0, k1 = 100.0, k2 = 0.01, k3 = 1;
    const double Tmax = 100.0; vector<int> initial_state = {0, 0};
    ofstream fout("../data/q4.dat");
    vector<Reaction> reactions = get_reactions(g1, k1, k2, k3);
    Simulator sim(initial_state, reactions, MYSEED);
    sim.run(Tmax, [&](double t, const vector<int>& x) {
        fout << t << ' ' << x[0] << ' ' << x[1] << '\n';
    });
    fout.close();
    return 0;
}

