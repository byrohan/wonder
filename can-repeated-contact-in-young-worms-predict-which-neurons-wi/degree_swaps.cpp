// Sample binary directed graphs on fixed candidate support with exact degrees.
// Input rows carry the endpoint indices, stratum, label and three tie-end ranks.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct Candidate {
    int pre, post, stratum, observed;
    std::array<int, 3> rank;
};

double average_precision(const std::vector<Candidate>& rows,
                         const std::vector<int>& edges, int feature) {
    std::vector<int> ranks;
    ranks.reserve(edges.size());
    for (int edge : edges) ranks.push_back(rows[edge].rank[feature]);
    std::sort(ranks.begin(), ranks.end());
    double sum = 0;
    for (size_t i = 0; i < ranks.size();) {
        size_t j = i + 1;
        while (j < ranks.size() && ranks[j] == ranks[i]) ++j;
        sum += (j-i) * static_cast<double>(j) / ranks[i];
        i = j;
    }
    return sum / ranks.size();
}

#include "degree_trades.hpp"

int main(int argc, char** argv) {
    if (argc < 6 || argc > 7) return 2;
    const bool trades = argc == 7 && std::string(argv[6]) == "trade";
    const bool stratified = std::stoi(argv[1]) != 0;
    const int burn = std::stoi(argv[2]), stride = std::stoi(argv[3]), draws = std::stoi(argv[4]);
    std::mt19937_64 rng(std::stoull(argv[5]));
    int n, count;
    if (!(std::cin >> n >> count) || n < 1 || count < 1) return 2;
    std::vector<Candidate> rows(count);
    std::vector<int> lookup(n*n, -1), edges;
    std::vector<bool> occupied(count, false);
    int strata = 0;
    for (int i = 0; i < count; ++i) {
        Candidate& r = rows[i];
        if (!(std::cin >> r.pre >> r.post >> r.stratum >> r.observed
                      >> r.rank[0] >> r.rank[1] >> r.rank[2])) return 2;
        if (r.pre < 0 || r.pre >= n || r.post < 0 || r.post >= n ||
            r.pre == r.post || r.stratum < 0 || lookup[r.pre*n+r.post] != -1) return 2;
        lookup[r.pre*n+r.post] = i;
        strata = std::max(strata, r.stratum+1);
        if (r.observed) {
            occupied[i] = true;
            edges.push_back(i);
        }
    }
    if (edges.empty()) return 2;
    auto totals = [&]() {
        std::vector<int> values(2*n + (stratified ? strata : 0), 0);
        for (int i : edges) {
            const auto& r = rows[i];
            ++values[r.pre];
            ++values[n+r.post];
            if (stratified) ++values[2*n+r.stratum];
        }
        return values;
    };
    const auto required = totals();
    BlockTrade trade(rows, lookup, n, strata, stratified);
    std::uniform_int_distribution<int> pick(0, static_cast<int>(edges.size())-1);
    auto step = [&]() {
        const int i = pick(rng), j = pick(rng);
        const auto& p = rows[edges[i]];
        const auto& q = rows[edges[j]];
        if (p.pre == q.pre || p.post == q.post) return false;
        const int x = lookup[p.pre*n+q.post], y = lookup[q.pre*n+p.post];
        if (x < 0 || y < 0 || occupied[x] || occupied[y]) return false;
        if (stratified && !((p.stratum == rows[x].stratum && q.stratum == rows[y].stratum) ||
                            (p.stratum == rows[y].stratum && q.stratum == rows[x].stratum))) return false;
        occupied[edges[i]] = occupied[edges[j]] = false;
        occupied[x] = occupied[y] = true;
        edges[i] = x;
        edges[j] = y;
        return true;
    };
    std::cout << "draw,proposed,accepted,retained,birth_area,any_count,mean_area\n" << std::setprecision(11);
    for (int k = 0; k <= draws; ++k) {
        const long long proposals = static_cast<long long>(k == 0 ? burn : stride) * (trades ? n : edges.size());
        int accepted = 0;
        for (long long j = 0; j < proposals; ++j) accepted += trades ? trade.sample(occupied, rng) : step();
        if (trades) {
            edges.clear();
            for (int i = 0; i < count; ++i) if (occupied[i]) edges.push_back(i);
        }
        if (totals() != required) throw std::runtime_error("Degree or stratum invariant failed");
        if (k == 0) continue;
        int retained = 0;
        for (int e : edges) retained += rows[e].observed;
        std::cout << k << ',' << proposals << ',' << accepted << ',' << retained;
        for (int s = 0; s < 3; ++s) std::cout << ',' << average_precision(rows, edges, s);
        std::cout << '\n';
    }
}
