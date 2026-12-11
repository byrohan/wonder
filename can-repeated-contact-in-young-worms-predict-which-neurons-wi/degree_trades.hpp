// Conditional block update for two sources, or for two targets.
// The list of eligible cell pairs and the number occupied in each row/column
// are invariant. Choosing a block is therefore symmetric under reassignment.
struct BlockTrade {
    using Pair = std::pair<int, int>;
    const std::vector<Candidate>& rows;
    std::vector<std::vector<Pair>> blocks;
    std::vector<int> quota;
    bool strict;

    BlockTrade(const std::vector<Candidate>& input, const std::vector<int>& lookup,
               int n, int strata, bool constrained) : rows(input), quota(strata), strict(constrained) {
        for (int axis = 0; axis < 2; ++axis) {
            std::vector<int> degree(n);
            for (const auto& r : rows) if (r.observed) ++degree[axis ? r.post : r.pre];
            for (int a = 0; a < n; ++a) for (int b = a+1; b < n; ++b) {
                if (degree[a] == 0 || degree[b] == 0) continue;
                std::vector<Pair> both;
                for (int k = 0; k < n; ++k) {
                    int x = axis ? lookup[k*n+a] : lookup[a*n+k];
                    int y = axis ? lookup[k*n+b] : lookup[b*n+k];
                    if (x >= 0 && y >= 0) both.emplace_back(x, y);
                }
                if (both.size() >= 2) blocks.push_back(std::move(both));
            }
        }
    }

    bool sample(std::vector<bool>& occupied, std::mt19937_64& rng) {
        const auto& block = blocks[std::uniform_int_distribution<size_t>(0, blocks.size()-1)(rng)];
        std::vector<Pair> mobile;
        for (const auto& p : block)
            if (occupied[p.first] != occupied[p.second]) mobile.push_back(p);
        if (mobile.size() < 2) return false;
        // Restrict to a random set of 10 mobile partners when the block is large.
        // The mobile set itself stays fixed after redistributing these partners.
        if (mobile.size() > 10) {
            std::shuffle(mobile.begin(), mobile.end(), rng);
            mobile.resize(10);
        }
        int original = 0, need = 0;
        for (size_t i = 0; i < mobile.size(); ++i) {
            const auto& p = mobile[i];
            if (occupied[p.first]) { original |= 1 << i; ++need; }
        }
        if (need == 0 || need == static_cast<int>(mobile.size())) return false;
        if (strict) {
            for (const auto& p : mobile) ++quota[rows[occupied[p.first] ? p.first : p.second].stratum];
        }
        int choices = 0, chosen = original;
        auto enumerate = [&](auto&& self, size_t i, int left, int mask) -> void {
            if (i == mobile.size()) {
                ++choices;
                if (std::uniform_int_distribution<int>(1, choices)(rng) == 1) chosen = mask;
                return;
            }
            const auto& p = mobile[i];
            for (int use_first = 0; use_first <= 1; ++use_first) {
                const int new_left = left-use_first;
                if (new_left < 0 || new_left > static_cast<int>(mobile.size()-i-1)) continue;
                const int category = rows[use_first ? p.first : p.second].stratum;
                if (strict && quota[category] == 0) continue;
                if (strict) --quota[category];
                self(self, i+1, new_left, mask | (use_first << i));
                if (strict) ++quota[category];
            }
        };
        enumerate(enumerate, 0, need, 0);
        if (choices == 0) throw std::runtime_error("Original assignment missing");
        for (size_t i = 0; i < mobile.size(); ++i) {
            const auto& p = mobile[i];
            if (strict) quota[rows[occupied[p.first] ? p.first : p.second].stratum] = 0;
            occupied[p.first] = (chosen & (1 << i)) != 0;
            occupied[p.second] = !occupied[p.first];
        }
        return chosen != original;
    }
};
