#ifndef INCLUDED_SDSL_SELECT_SUPPORT_SPIDER
#define INCLUDED_SDSL_SELECT_SUPPORT_SPIDER

#include <sdsl/int_vector.hpp>
#include <sdsl/rank_support_v.hpp>
#include <vector>

// SPIDER-style interleaved layout for the select operation.
//
// Inspired by Laws et al. (SEA 2024, arXiv:2405.05214), this implementation
// co-locates rank metadata and bit data in the same cache line.  When binary
// search visits a block, the metadata comparison value AND the raw bit words
// needed for the final scan are fetched together in a single cache-line load —
// eliminating the second memory trip to a separate bit-vector allocation that
// Eytzinger and vEB incur after they finish their tree traversal.
//
// Layout (per block):
//   Word 0 : (cumulative_rank << 32) | block_id   [metadata]
//   Words 1-6 : 6 raw 64-bit words of bit data    [data]
//   STRIDE  = 7 words = 56 bytes < 64 bytes (fits in one x86 L1 cache line)
//
// Block size = 384 bits = 6 × 64-bit words.
// For a 1B-bit vector: ~2.6M blocks → binary search depth ≈ log2(2.6M) ≈ 22.
//
// Query procedure:
//   1. Binary search over m_interleaved[mid * STRIDE + 0] metadata words to
//      find the rightmost block whose cumulative rank < target_rank.
//   2. Scan the co-located bit data words at m_interleaved[best * STRIDE + 1..6].
//      These words are already in L1 cache from step 1.
//   3. Popcount + __builtin_ctzll to locate the exact bit position.

namespace sdsl {

template<uint8_t t_b=1, uint8_t t_pat_len=1>
class select_support_spider {
    public:
        typedef bit_vector::size_type size_type;

    private:
        const bit_vector* m_v;
        rank_support_v<1> m_rank;

        // Interleaved array: for block b,
        //   m_interleaved[b * STRIDE + 0] = metadata word
        //   m_interleaved[b * STRIDE + 1..STRIDE-1] = bit data words
        std::vector<uint64_t> m_interleaved;

        static const uint64_t BITS_PER_BLOCK = 384;   // 6 × 64
        static const uint64_t WORDS_PER_BLOCK = 6;
        static const uint64_t STRIDE          = 7;    // 1 metadata + 6 data

        uint64_t m_num_blocks;

    public:
        explicit select_support_spider(const bit_vector* v = nullptr) {
            set_vector(v);
            if (v == nullptr || v->size() == 0) return;

            m_v = v;
            sdsl::util::init_support(m_rank, m_v);

            m_num_blocks = (m_v->size() + BITS_PER_BLOCK - 1) / BITS_PER_BLOCK;

            const uint64_t* raw_data  = m_v->data();
            uint64_t        words_total = (m_v->size() + 63) / 64;

            m_interleaved.resize(m_num_blocks * STRIDE, 0ULL);

            for (uint64_t b = 0; b < m_num_blocks; ++b) {
                // Metadata word: cumulative rank at the start of this block.
                uint64_t cum_rank = m_rank(b * BITS_PER_BLOCK);
                m_interleaved[b * STRIDE] = (cum_rank << 32) | (b & 0xFFFFFFFFULL);

                // Copy the raw bit data words for this block.
                uint64_t word_start = b * WORDS_PER_BLOCK;
                for (uint64_t w = 0; w < WORDS_PER_BLOCK; ++w) {
                    uint64_t wi = word_start + w;
                    m_interleaved[b * STRIDE + 1 + w] =
                        (wi < words_total) ? raw_data[wi] : 0ULL;
                }
            }
        }

        inline uint64_t operator()(uint64_t target_rank) const {
            if (target_rank == 0 || target_rank > m_rank(m_v->size())) {
                return m_v->size();
            }

            // Phase 1: Binary search over strided metadata words.
            // Find the rightmost block whose cumulative rank < target_rank.
            uint64_t lo = 0;
            uint64_t hi = m_num_blocks - 1;
            uint64_t best_entry = 0; // default: block 0 (rank=0)

            while (lo <= hi) {
                uint64_t mid  = lo + (hi - lo) / 2;
                uint64_t meta = m_interleaved[mid * STRIDE]; // metadata word
                uint64_t rank = meta >> 32;

                if (rank < target_rank) {
                    best_entry = mid;
                    lo = mid + 1;
                } else {
                    if (mid == 0) break;
                    hi = mid - 1;
                }
            }

            // Phase 2: Scan the co-located bit data (already in L1 cache).
            // The 6 data words immediately follow the metadata word that was
            // just accessed in the last binary search iteration.
            uint64_t current_rank = m_interleaved[best_entry * STRIDE] >> 32;

            for (uint64_t w = 0; w < WORDS_PER_BLOCK; ++w) {
                uint64_t word = m_interleaved[best_entry * STRIDE + 1 + w];

                if (t_b == 0) word = ~word;

                uint64_t ones_in_word = __builtin_popcountll(word);

                if (current_rank + ones_in_word >= target_rank) {
                    // Target bit is inside this word.
                    // Use __builtin_ctzll to skip trailing zeros efficiently.
                    uint64_t needed  = target_rank - current_rank;
                    uint64_t bit_idx = (best_entry * BITS_PER_BLOCK) + (w * 64);

                    while (needed > 0) {
                        uint64_t tz = __builtin_ctzll(word); // skip trailing zeros
                        word    >>= tz;
                        bit_idx  += tz;
                        --needed;
                        if (needed == 0) return bit_idx;
                        word    >>= 1; // consume the set bit
                        ++bit_idx;
                    }
                } else {
                    current_rank += ones_in_word;
                }
            }

            // Fallback: target not found in the interleaved block (shouldn't
            // happen for valid queries, but guard against edge cases at the
            // last block where words_total may not be a multiple of WORDS_PER_BLOCK).
            // Continue scanning using the original bit vector.
            {
                uint64_t word_idx    = (best_entry + 1) * WORDS_PER_BLOCK;
                uint64_t words_total = (m_v->size() + 63) / 64;
                const uint64_t* raw_data = m_v->data();

                while (word_idx < words_total) {
                    uint64_t word = raw_data[word_idx];

                    if (t_b == 0) word = ~word;

                    uint64_t ones_in_word = __builtin_popcountll(word);

                    if (current_rank + ones_in_word >= target_rank) {
                        uint64_t needed  = target_rank - current_rank;
                        uint64_t bit_idx = word_idx * 64;

                        while (needed > 0) {
                            uint64_t tz = __builtin_ctzll(word);
                            word    >>= tz;
                            bit_idx  += tz;
                            --needed;
                            if (needed == 0) return bit_idx;
                            word    >>= 1;
                            ++bit_idx;
                        }
                    } else {
                        current_rank += ones_in_word;
                        ++word_idx;
                    }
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

            uint64_t sz = m_interleaved.size();
            written_bytes += sdsl::write_member(sz, out, child, "interleaved_size");
            out.write(reinterpret_cast<const char*>(m_interleaved.data()),
                      sz * sizeof(uint64_t));
            written_bytes += sz * sizeof(uint64_t);

            written_bytes += sdsl::write_member(m_num_blocks, out, child, "num_blocks");
            sdsl::structure_tree::add_size(child, written_bytes);
            return written_bytes;
        }

        void load(std::istream& in) {
            m_rank.load(in, m_v);

            uint64_t sz = 0;
            sdsl::read_member(sz, in);
            m_interleaved.resize(sz);
            in.read(reinterpret_cast<char*>(m_interleaved.data()),
                    sz * sizeof(uint64_t));

            sdsl::read_member(m_num_blocks, in);
        }
};

} // namespace sdsl
#endif
