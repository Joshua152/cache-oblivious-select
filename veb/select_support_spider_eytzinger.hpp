#ifndef INCLUDED_SDSL_SELECT_SUPPORT_SPIDER_EYTZINGER
#define INCLUDED_SDSL_SELECT_SUPPORT_SPIDER_EYTZINGER

#include <sdsl/int_vector.hpp>
#include <sdsl/rank_support_v.hpp>
#include <vector>
#include <functional>

// SPIDER + Eytzinger hybrid select support.
//
// Combines two independent optimizations:
//   1. Eytzinger (BFS/level-order) layout — cache-oblivious tree traversal
//      that keeps upper levels spatially contiguous, reducing L1 cache misses
//      vs. a plain sorted array (binary search) or vEB.
//   2. SPIDER-style data co-location — each tree "slot" stores both the rank
//      metadata word AND the raw bit data words in a single 56-byte block,
//      fitting in one x86 L1 cache line (< 64 bytes) or half an M2 line
//      (128 bytes), so the final bit scan is free after the traversal lands.
//
// Layout (1-indexed Eytzinger array of STRIDE-word slots):
//   slot k  →  m_tree[k*STRIDE .. k*STRIDE + STRIDE-1]
//     word 0:  (cum_rank << 32) | block_id   [metadata]
//     word 1-6: 6 raw 64-bit words of bit data for this block
//   Children of slot k: left = 2k, right = 2k+1.
//   Slot 0 is unused (wasted by 1-indexing convention).
//
// Constants (same as select_support_spider):
//   BITS_PER_BLOCK  = 384  (6 × 64-bit words)
//   WORDS_PER_BLOCK = 6
//   STRIDE          = 7    (56 bytes per slot)
//
// For a 1B-bit vector:
//   num_blocks ≈ 2.6M  →  padded to 2^22-1 ≈ 4.2M slots
//   total tree size ≈ 4.2M × 56 bytes ≈ 235 MB
//
// Query procedure:
//   Phase 1: Branchless Eytzinger traversal over m_tree[k*STRIDE] metadata
//            words with stride-aware prefetch; tracks best_k (last slot whose
//            rank was < target_rank) using a CMOV.
//   Phase 2: Scan co-located bit data at m_tree[best_k*STRIDE + 1..6].
//            These words were already fetched into L1 during Phase 1.
//   Fallback: for the rare partial last-block edge case, continue scanning
//             the original bit vector.

namespace sdsl {

template<uint8_t t_b=1, uint8_t t_pat_len=1>
class select_support_spider_eytzinger {
    public:
        typedef bit_vector::size_type size_type;

    private:
        const bit_vector* m_v;
        rank_support_v<1> m_rank;

        // 1-indexed Eytzinger array of STRIDE-word slots.
        std::vector<uint64_t> m_tree;

        static const uint64_t BITS_PER_BLOCK  = 384;  // 6 × 64
        static const uint64_t WORDS_PER_BLOCK = 6;
        static const uint64_t STRIDE          = 7;    // 1 metadata + 6 data

        uint64_t m_num_blocks;
        uint64_t m_padded_size;  // = 2^h - 1 for smallest h with 2^h-1 >= num_blocks
        uint64_t m_block0_k;     // Eytzinger slot index of block 0 (leftmost leaf)
                                 // = (m_padded_size + 1) / 2

        void compute_padded_size() {
            m_padded_size = 1;
            if (m_num_blocks > 1) {
                while (m_padded_size < m_num_blocks)
                    m_padded_size = (m_padded_size << 1) + 1;
            }
        }

    public:
        explicit select_support_spider_eytzinger(const bit_vector* v = nullptr) {
            set_vector(v);
            if (v == nullptr || v->size() == 0) return;

            m_v = v;
            sdsl::util::init_support(m_rank, m_v);

            m_num_blocks = (m_v->size() + BITS_PER_BLOCK - 1) / BITS_PER_BLOCK;
            compute_padded_size();

            // Block 0 (cum_rank = 0) is always the in-order minimum, placed at
            // the leftmost leaf of the complete Eytzinger tree.
            // For padded_size = 2^h - 1 (complete tree), leftmost leaf = 2^(h-1).
            // That equals (padded_size + 1) / 2 for any h.
            m_block0_k = (m_padded_size + 1) / 2;

            // Allocate (padded_size + 1) slots × STRIDE words.
            // Slot 0 unused; slots 1..padded_size are valid.
            // Pre-fill all slots with sentinels: metadata = all-ones (rank=max_uint32 > any
            // valid target), data words = 0 (safe for scan; will never be reached by valid
            // binary search since sentinel rank is never < target_rank).
            m_tree.assign((m_padded_size + 1) * STRIDE, 0ULL);
            for (uint64_t k = 1; k <= m_padded_size; ++k)
                m_tree[k * STRIDE] = 0xFFFFFFFFFFFFFFFFULL;

            const uint64_t* raw_data    = m_v->data();
            const uint64_t  words_total = (m_v->size() + 63) / 64;

            // In-order traversal: visits Eytzinger slots left-to-right,
            // which corresponds to blocks in sorted (ascending rank) order —
            // block 0, 1, 2, ..., num_blocks-1 — followed by sentinels.
            uint64_t build_idx = 0;

            std::function<void(uint64_t)> build_tree = [&](uint64_t i) {
                if (i > m_padded_size) return;

                build_tree(2 * i);         // left subtree first

                if (build_idx < m_num_blocks) {
                    uint64_t b        = build_idx;
                    uint64_t cum_rank = m_rank(b * BITS_PER_BLOCK);
                    // Write metadata word
                    m_tree[i * STRIDE] = (cum_rank << 32) | (b & 0xFFFFFFFFULL);
                    // Copy 6 raw data words; zero-pad beyond end of bit vector
                    uint64_t word_start = b * WORDS_PER_BLOCK;
                    for (uint64_t w = 0; w < WORDS_PER_BLOCK; ++w) {
                        uint64_t wi = word_start + w;
                        m_tree[i * STRIDE + 1 + w] =
                            (wi < words_total) ? raw_data[wi] : 0ULL;
                    }
                }
                // else: slot already filled with sentinel above
                ++build_idx;

                build_tree(2 * i + 1);     // right subtree
            };

            if (m_padded_size > 0) build_tree(1);
        }

        inline uint64_t operator()(uint64_t target_rank) const {
            if (target_rank == 0 || target_rank > m_rank(m_v->size()))
                return m_v->size();

            const uint64_t* T = m_tree.data();

            // ---- Phase 1: Branchless Eytzinger traversal ----
            // Traverse STRIDE-wide slots. At each slot, compare the metadata
            // rank against target_rank and update best_k via CMOV.
            //
            // Initialization: best_k = m_block0_k (Eytzinger slot of block 0).
            // Block 0 always has cum_rank=0 < target_rank (valid target_rank >= 1),
            // so the traversal ALWAYS sets best_k at least to m_block0_k.
            // The initialization is therefore a safe default that is always
            // overwritten on the first go_right=1 step at or before the leftmost
            // leaf.
            uint64_t k      = 1;
            uint64_t best_k = m_block0_k;

            while (k <= m_padded_size) {
                // Stride-aware prefetch: 2 Eytzinger levels ahead.
                // In plain Eytzinger: __builtin_prefetch(&E[k*4]).
                // Here each "element" is STRIDE words, so the same lookahead
                // translates to word offset (k*4)*STRIDE.
                __builtin_prefetch(T + (k * 4) * STRIDE, 0, 1);

                uint64_t meta = T[k * STRIDE];       // load metadata word
                uint64_t rank = meta >> 32;

                // Branchless: go_right is 1 when this block's start rank is
                // strictly less than target_rank, 0 otherwise.
                uint64_t go_right = (uint64_t)(rank < target_rank);
                best_k = go_right ? k : best_k;      // CMOV: track rightmost valid slot
                k = (k << 1) + go_right;
            }

            // ---- Phase 2: Scan co-located bit data ----
            // The data words at m_tree[best_k*STRIDE + 1..6] were loaded into
            // L1 cache during Phase 1's last visit to best_k's slot.
            uint64_t meta_bk      = T[best_k * STRIDE];
            uint64_t current_rank = meta_bk >> 32;
            uint64_t block_id     = meta_bk & 0xFFFFFFFFULL;
            const uint64_t* dp    = T + best_k * STRIDE + 1;

            for (uint64_t w = 0; w < WORDS_PER_BLOCK; ++w) {
                uint64_t word = dp[w];
                if (t_b == 0) word = ~word;

                uint64_t ones = __builtin_popcountll(word);
                if (current_rank + ones >= target_rank) {
                    uint64_t needed  = target_rank - current_rank;
                    uint64_t bit_idx = block_id * BITS_PER_BLOCK + w * 64;

                    while (needed > 0) {
                        uint64_t tz = __builtin_ctzll(word);
                        word    >>= tz;
                        bit_idx  += tz;
                        --needed;
                        if (needed == 0) return bit_idx;
                        word    >>= 1;
                        ++bit_idx;
                    }
                }
                current_rank += ones;
            }

            // ---- Fallback ----
            // Reached only for the partial last block when its tail data words
            // were zero-padded during build and the target bit is beyond the
            // 6 co-located words.  Continues scanning m_v->data() from the
            // next word of the block.
            {
                uint64_t word_idx    = (block_id + 1) * WORDS_PER_BLOCK;
                uint64_t words_total = (m_v->size() + 63) / 64;
                const uint64_t* raw  = m_v->data();

                while (word_idx < words_total) {
                    uint64_t word = raw[word_idx];
                    if (t_b == 0) word = ~word;

                    uint64_t ones = __builtin_popcountll(word);
                    if (current_rank + ones >= target_rank) {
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
                    }
                    current_rank += ones;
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

            uint64_t sz = m_tree.size();
            written_bytes += sdsl::write_member(sz, out, child, "tree_size");
            out.write(reinterpret_cast<const char*>(m_tree.data()),
                      sz * sizeof(uint64_t));
            written_bytes += sz * sizeof(uint64_t);

            written_bytes += sdsl::write_member(m_num_blocks,  out, child, "num_blocks");
            written_bytes += sdsl::write_member(m_padded_size, out, child, "padded_size");
            written_bytes += sdsl::write_member(m_block0_k,    out, child, "block0_k");
            sdsl::structure_tree::add_size(child, written_bytes);
            return written_bytes;
        }

        void load(std::istream& in) {
            m_rank.load(in, m_v);

            uint64_t sz = 0;
            sdsl::read_member(sz, in);
            m_tree.resize(sz);
            in.read(reinterpret_cast<char*>(m_tree.data()),
                    sz * sizeof(uint64_t));

            sdsl::read_member(m_num_blocks,  in);
            sdsl::read_member(m_padded_size, in);
            sdsl::read_member(m_block0_k,    in);
        }
};

} // namespace sdsl
#endif
