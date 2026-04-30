#include <iostream>
#include <sdsl/bit_vectors.hpp>

using namespace std;
using namespace sdsl;

class select_support_binary_search {
private:
    const sdsl::bit_vector* m_v;
    sdsl::rank_support_v<1> m_rank; // Jacobson's rank

public:
    select_support_binary_search(const sdsl::bit_vector* v = nullptr) {
        if (v != nullptr) {
            m_v = v;
            sdsl::util::init_support(m_rank, m_v); // build the rank directory of the bit vec
        }
    }

    uint64_t operator()(uint64_t target_rank) const {
        if (target_rank == 0 || target_rank > m_rank(m_v->size())) {
            return m_v->size();
        }

        uint64_t l = 0;
        uint64_t r = m_v->size() - 1;
        while (l < r) {
            uint64_t mid = l + (r - l) / 2;

            if (m_rank(mid + 1) >= target_rank) {
                r = mid;
            } else {
                l = mid + 1;
            }
        }

        return l;
    }
};