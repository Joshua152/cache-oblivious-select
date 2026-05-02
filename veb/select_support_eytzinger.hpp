#ifndef INCLUDED_SDSL_SELECT_SUPPORT_EYTZINGER
#define INCLUDED_SDSL_SELECT_SUPPORT_EYTZINGER

#include <sdsl/int_vector.hpp>
#include <sdsl/rank_support_v.hpp>
#include <vector>
#include <functional>

// Reference: https://algorithmica.org/en/eytzinger  
namespace sdsl {

template<uint8_t t_b=1, uint8_t t_pat_len=1>
class select_support_eytzinger {
    public:
        typedef bit_vector::size_type size_type;

    private:
        const bit_vector* m_v; 
        rank_support_v<1> m_rank;
        
        // 1-based Eytzinger Array
        std::vector<uint64_t> m_eytzinger; 
        
        uint64_t m_block_size;
        uint64_t m_padded_size; // Size of the perfect binary tree

    public:
        // ==========================================
        // CONSTRUCTOR
        // ==========================================
        explicit select_support_eytzinger(const bit_vector* v = nullptr) {
            set_vector(v);
            if (v == nullptr || v->size() == 0) return;

            m_v = v;
            sdsl::util::init_support(m_rank, m_v);
            
            m_block_size = 512; 

            // 1. Calculate perfect binary tree size
            uint64_t num_blocks = (m_v->size() + m_block_size - 1) / m_block_size;
            m_padded_size = 1;
            if (num_blocks > 0) {
                while (m_padded_size < num_blocks) {
                    m_padded_size = (m_padded_size << 1) + 1;
                }   
            }
            
            // 2. Sample the ranks
            std::vector<uint64_t> sorted_ranks;
            sorted_ranks.reserve(m_padded_size);

            for (uint64_t block_id = 0; block_id < num_blocks; ++block_id) {
                uint64_t current_rank = m_rank(block_id * m_block_size);
                uint64_t packed_value = (current_rank << 32) | (block_id & 0xFFFFFFFF);
                sorted_ranks.push_back(packed_value);
            }

            // Pad with infinity to complete the perfect tree
            uint64_t packed_infinity = 0xFFFFFFFFFFFFFFFFULL;
            while (sorted_ranks.size() < m_padded_size) {
                sorted_ranks.push_back(packed_infinity);
            }

            // 3. Build the Eytzinger Array
            // Size is padded_size + 1 because Eytzinger is strictly 1-based index
            m_eytzinger.assign(m_padded_size + 1, 0);
            
            int build_idx = 0;
            std::function<void(int)> build_eytzinger_tree = [&](int i) {
                if (i <= m_padded_size) {
                    build_eytzinger_tree(2 * i);               // Left Child
                    m_eytzinger[i] = sorted_ranks[build_idx++]; // Process Node
                    build_eytzinger_tree(2 * i + 1);           // Right Child
                }
            };
            
            if (m_padded_size > 0) {
                build_eytzinger_tree(1);
            }
        }

        // ==========================================
        // QUERY PHASE (Highly Optimized)
        // ==========================================
        inline uint64_t operator()(uint64_t target_rank) const {
            if (target_rank == 0 || target_rank > m_rank(m_v->size())) {
                return m_v->size();
            }

            // Extract raw pointer for 0-overhead fetches
            const uint64_t* E = m_eytzinger.data();
            
            uint64_t k = 1; // Eytzinger root is always 1
            uint64_t best_val = (uint64_t)-1;

            // Phase 1: 100% Branchless Eytzinger Traversal
            while (k <= m_padded_size) {
                // Hint the CPU hardware prefetcher 2 levels down the tree
                __builtin_prefetch(&E[k * 4]); 

                uint64_t val = E[k];
                uint64_t rank = val >> 32;
                
                // No 'if' statements. Evaluated to 1 (go right) or 0 (go left)
                uint64_t go_right = (rank < target_rank);
                
                // CMOV instruction ensures no pipeline flushes
                best_val = go_right ? val : best_val;
                k = (k << 1) + go_right;
            }

            if (best_val == (uint64_t)-1) best_val = 0; 

            uint64_t block_id = best_val & 0xFFFFFFFF;
            uint64_t current_rank = best_val >> 32;
            
            // Phase 2: Hyper-fast Hardware Popcount Scan
            // We read the raw 64-bit chunks from the bit-vector instead of 1 bit at a time
            uint64_t word_idx = (block_id * m_block_size) / 64;
            uint64_t words_total = (m_v->size() + 63) / 64;
            const uint64_t* raw_data = m_v->data();

            while (word_idx < words_total) {
                uint64_t word = raw_data[word_idx];
                
                // If we are looking for 0s, invert the word so popcount counts the zeros
                if (t_b == 0) word = ~word; 

                uint64_t ones_in_word = __builtin_popcountll(word);

                if (current_rank + ones_in_word >= target_rank) {
                    // The target bit is inside this specific 64-bit word!
                    uint64_t needed = target_rank - current_rank;
                    uint64_t bit_idx = word_idx * 64;
                    
                    // Tiny loop to find the exact bit within the 64-bit word
                    while (needed > 0) {
                        if (word & 1) needed--;
                        if (needed == 0) return bit_idx;
                        word >>= 1;
                        bit_idx++;
                    }
                } else {
                    current_rank += ones_in_word;
                    word_idx++;
                }
            }

            return m_v->size(); 
        }

        // ==========================================
        // BOILERPLATE & SERIALIZATION
        // ==========================================
        void set_vector(const bit_vector* v=nullptr) {
            m_v = v;
        }

        size_type serialize(std::ostream& out, structure_tree_node* v=nullptr, std::string name="") const {
            structure_tree_node* child = structure_tree::add_child(v, name, sdsl::util::class_name(*this));
            size_type written_bytes = 0;
            written_bytes += m_rank.serialize(out, child, "rank_support");
            
            uint64_t eytz_size = m_eytzinger.size();
            written_bytes += sdsl::write_member(eytz_size, out, child, "eytzinger_size");
            out.write((char*)m_eytzinger.data(), eytz_size * sizeof(uint64_t));
            written_bytes += eytz_size * sizeof(uint64_t);

            written_bytes += sdsl::write_member(m_block_size, out, child, "block_size");
            written_bytes += sdsl::write_member(m_padded_size, out, child, "padded_size");
            sdsl::structure_tree::add_size(child, written_bytes);
            return written_bytes;
        }

        void load(std::istream& in) {
            m_rank.load(in, m_v);
            
            uint64_t eytz_size = 0;
            sdsl::read_member(eytz_size, in);
            m_eytzinger.resize(eytz_size);
            in.read((char*)m_eytzinger.data(), eytz_size * sizeof(uint64_t));

            sdsl::read_member(m_block_size, in);
            sdsl::read_member(m_padded_size, in);
        }
};

} // end namespace sdsl
#endif