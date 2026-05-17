#ifndef INCLUDED_SDSL_SELECT_SUPPORT_BINARY_SEARCH_BLOCK
#define INCLUDED_SDSL_SELECT_SUPPORT_BINARY_SEARCH_BLOCK

#include <sdsl/int_vector.hpp>
#include <sdsl/rank_support_v.hpp>
#include <vector>

// Block-based binary search select.
//
// Instead of binary-searching over individual bit positions (as the original
// select_support_binary_search does), this implementation pre-builds a sorted
// array of (cumulative_rank, block_id) values — identical to the array that
// the Eytzinger and vEB layouts are built from — and performs standard binary
// search over that array.  The final answer is resolved with a popcount-based
// word scan, also identical to the Eytzinger implementation.
//
// Purpose: this serves as a direct apples-to-apples baseline for the
// cache-oblivious layouts.  Any performance difference between this and
// Eytzinger/vEB is attributable solely to the memory layout of the search
// structure, not to pre-computation or scanning strategy.

namespace sdsl {

template<uint8_t t_b=1, uint8_t t_pat_len=1>
class select_support_binary_search_block {
    public:
        typedef bit_vector::size_type size_type;

    private:
        const bit_vector* m_v;
        rank_support_v<1> m_rank;

        // Sorted array of packed (rank, block_id) values.
        // Upper 32 bits: cumulative rank at the START of the block.
        // Lower 32 bits: block_id.
        std::vector<uint64_t> m_sorted_ranks;

        uint64_t m_block_size;
        uint64_t m_num_blocks;

    public:
        explicit select_support_binary_search_block(const bit_vector* v = nullptr) {
            set_vector(v);
            if (v == nullptr || v->size() == 0) return;

            m_v = v;
            sdsl::util::init_support(m_rank, m_v);

            m_block_size = 512;
            m_num_blocks = (m_v->size() + m_block_size - 1) / m_block_size;

            m_sorted_ranks.reserve(m_num_blocks);
            for (uint64_t block_id = 0; block_id < m_num_blocks; ++block_id) {
                uint64_t current_rank = m_rank(block_id * m_block_size);
                uint64_t packed = (current_rank << 32) | (block_id & 0xFFFFFFFFULL);
                m_sorted_ranks.push_back(packed);
            }
        }

        inline uint64_t operator()(uint64_t target_rank) const {
            if (target_rank == 0 || target_rank > m_rank(m_v->size())) {
                return m_v->size();
            }

            // Binary search: find the rightmost block whose cumulative rank
            // at block start is strictly less than target_rank.
            // Invariant: answer lies in [best_block_id * block_size, next_block).
            uint64_t lo = 0;
            uint64_t hi = m_num_blocks - 1;
            uint64_t best_val = 0; // packed (rank=0, block_id=0) sentinel

            while (lo <= hi) {
                uint64_t mid = lo + (hi - lo) / 2;
                uint64_t val  = m_sorted_ranks[mid];
                uint64_t rank = val >> 32;

                if (rank < target_rank) {
                    best_val = val;
                    lo = mid + 1;
                } else {
                    if (mid == 0) break;
                    hi = mid - 1;
                }
            }

            // Popcount-based word scan within the resolved block.
            uint64_t block_id     = best_val & 0xFFFFFFFFULL;
            uint64_t current_rank = best_val >> 32;

            uint64_t word_idx    = (block_id * m_block_size) / 64;
            uint64_t words_total = (m_v->size() + 63) / 64;
            const uint64_t* raw_data = m_v->data();

            while (word_idx < words_total) {
                uint64_t word = raw_data[word_idx];

                if (t_b == 0) word = ~word;

                uint64_t ones_in_word = __builtin_popcountll(word);

                if (current_rank + ones_in_word >= target_rank) {
                    // The target bit is inside this word.
                    // Use __builtin_ctzll to skip trailing zeros rather than
                    // testing bit-by-bit — same strategy as vEB and Eytzinger.
                    uint64_t needed  = target_rank - current_rank;
                    uint64_t bit_idx = word_idx * 64;

                    while (needed > 0) {
                        uint64_t tz = __builtin_ctzll(word); // skip zeros
                        word    >>= tz;
                        bit_idx  += tz;
                        --needed;
                        if (needed == 0) return bit_idx;
                        word    >>= 1; // consume the set bit
                        ++bit_idx;
                    }
                } else {
                    current_rank += ones_in_word;
                    ++word_idx;
                }
            }

            return m_v->size(); // should not be reached for valid queries
        }

        void set_vector(const bit_vector* v = nullptr) {
            m_v = v;
        }

        size_type serialize(std::ostream& out, structure_tree_node* v = nullptr,
                            std::string name = "") const {
            structure_tree_node* child = structure_tree::add_child(
                v, name, sdsl::util::class_name(*this));
            size_type written_bytes = 0;
            written_bytes += m_rank.serialize(out, child, "rank_support");

            uint64_t sz = m_sorted_ranks.size();
            written_bytes += sdsl::write_member(sz, out, child, "sorted_ranks_size");
            out.write(reinterpret_cast<const char*>(m_sorted_ranks.data()),
                      sz * sizeof(uint64_t));
            written_bytes += sz * sizeof(uint64_t);

            written_bytes += sdsl::write_member(m_block_size,  out, child, "block_size");
            written_bytes += sdsl::write_member(m_num_blocks,  out, child, "num_blocks");
            sdsl::structure_tree::add_size(child, written_bytes);
            return written_bytes;
        }

        void load(std::istream& in) {
            m_rank.load(in, m_v);

            uint64_t sz = 0;
            sdsl::read_member(sz, in);
            m_sorted_ranks.resize(sz);
            in.read(reinterpret_cast<char*>(m_sorted_ranks.data()),
                    sz * sizeof(uint64_t));

            sdsl::read_member(m_block_size, in);
            sdsl::read_member(m_num_blocks, in);
        }
};

} // namespace sdsl
#endif
