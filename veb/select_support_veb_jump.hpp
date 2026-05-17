#ifndef INCLUDED_SDSL_SELECT_SUPPORT_VEB
#define INCLUDED_SDSL_SELECT_SUPPORT_VEB

#include <sdsl/int_vector.hpp>
#include <sdsl/rank_support_v.hpp>
#include <vector>
#include <functional>
#include <iostream>

namespace sdsl {

template<uint8_t t_b=1, uint8_t t_pat_len=1>
class select_support_veb {
    public:
        typedef bit_vector::size_type size_type;

    private:
        const bit_vector* m_v; 
        rank_support_v<1> m_rank;
        
        std::vector<uint64_t> m_veb; 
        
        uint64_t m_h;
        uint64_t m_block_size;

        int m_h_top[65];
        int m_h_bot[65];
        uint64_t m_top_size[65];
        uint64_t m_bot_size[65];

        void init_jump_tables() {
            for (int h = 1; h <= 64; ++h) {
                m_h_top[h] = (h + 1) / 2;
                m_h_bot[h] = h / 2;
                m_top_size[h] = (1ULL << m_h_top[h]) - 1;
                m_bot_size[h] = (1ULL << m_h_bot[h]) - 1;
            }
        }

        void get_bottom_roots(uint64_t node, int current_depth, int target_depth, std::vector<uint64_t>& roots) {
            if (current_depth == target_depth) {
                roots.push_back(node);
                return;
            }
            get_bottom_roots(node * 2, current_depth + 1, target_depth, roots);
            get_bottom_roots(node * 2 + 1, current_depth + 1, target_depth, roots);
        }

        void build_veb(uint64_t bfs_root, int h, const std::vector<uint64_t>& bfs_tree, int& veb_idx) {
            if (h == 1) {
                m_veb[veb_idx++] = bfs_tree[bfs_root];
                return;
            }
            build_veb(bfs_root, m_h_top[h], bfs_tree, veb_idx);

            std::vector<uint64_t> bottom_roots;
            get_bottom_roots(bfs_root, 0, m_h_top[h], bottom_roots);

            for (uint64_t root : bottom_roots) {
                build_veb(root, m_h_bot[h], bfs_tree, veb_idx);
            }
        }

        uint64_t search_veb(uint64_t target, uint64_t& best_val, const uint64_t* veb_ptr) const {
            uint64_t stack_veb_idx[15];
            int stack_h[15];
            int stack_step[15];
            uint64_t stack_k[15];
            int sp = 0;

            stack_veb_idx[0] = 0;
            stack_h[0] = m_h;
            stack_step[0] = 0;

            uint64_t ret_val = 0;

            while (sp >= 0) {
                uint64_t veb_idx = stack_veb_idx[sp];
                int h = stack_h[sp];
                int step = stack_step[sp];

                if (h == 1) {
                    uint64_t val = veb_ptr[veb_idx];
                    uint64_t rank = val >> 32;

                    // Branchless comparison: rank < target evaluates to 0 or 1.
                    // Since sorted_ranks is monotonically increasing and the BST
                    // search always moves toward larger values, each successive
                    // "go_right" val strictly dominates the previous best — so a
                    // simple conditional move is correct without the extra > check.
                    uint64_t go_right = (uint64_t)(rank < target);
                    best_val = go_right ? val : best_val; // compiles to CMOV
                    ret_val = go_right;
                    sp--;
                    continue;
                }

                if (step == 0) {
                    stack_step[sp] = 1;
                    sp++;
                    stack_veb_idx[sp] = veb_idx;
                    stack_h[sp] = m_h_top[h];
                    stack_step[sp] = 0;
                    // Prefetch the root of the top subtree we are about to descend.
                    __builtin_prefetch(veb_ptr + veb_idx, 0, 1);
                } else if (step == 1) {
                    stack_step[sp] = 2;
                    stack_k[sp] = ret_val;
                    uint64_t bot_idx = veb_idx + m_top_size[h] + ret_val * m_bot_size[h];
                    sp++;
                    stack_veb_idx[sp] = bot_idx;
                    stack_h[sp] = m_h_bot[h];
                    stack_step[sp] = 0;
                    // Prefetch the root of the selected bottom subtree.
                    __builtin_prefetch(veb_ptr + bot_idx, 0, 1);
                } else {
                    ret_val = (stack_k[sp] << m_h_bot[h]) | ret_val;
                    sp--;
                }
            }
            return ret_val;
        }

    public:
        explicit select_support_veb(const bit_vector* v = nullptr) {
            init_jump_tables();
            set_vector(v);
            if (v == nullptr || v->size() == 0) return;

            m_v = v;
            sdsl::util::init_support(m_rank, m_v);
            
            m_block_size = 512; 

            uint64_t num_blocks = (m_v->size() + m_block_size - 1) / m_block_size;
            m_h = 1;
            uint64_t padded_size = 1;
            if (num_blocks > 0) {
                while (padded_size < num_blocks) {
                    m_h++;
                    padded_size = (1ULL << m_h) - 1;
                }   
            }
            
            std::vector<uint64_t> sorted_ranks;
            sorted_ranks.reserve(padded_size);

            for (uint64_t block_id = 0; block_id < num_blocks; ++block_id) {
                uint64_t current_rank = m_rank(block_id * m_block_size);
                uint64_t packed_value = (current_rank << 32) | (block_id & 0xFFFFFFFF);
                sorted_ranks.push_back(packed_value);
            }

            uint64_t packed_infinity = 0xFFFFFFFFFFFFFFFFULL;
            while (sorted_ranks.size() < padded_size) {
                sorted_ranks.push_back(packed_infinity);
            }

            std::vector<uint64_t> bfs_tree(padded_size + 1, 0);
            std::function<void(int, int, int)> build_bfs = [&](int left, int right, int bfs_idx) {
                if (left > right) return;
                int mid = left + (right - left) / 2;
                bfs_tree[bfs_idx] = sorted_ranks[mid];
                build_bfs(left, mid - 1, bfs_idx * 2);
                build_bfs(mid + 1, right, bfs_idx * 2 + 1);
            };
            build_bfs(0, padded_size - 1, 1);

            m_veb.assign(padded_size, 0);

            int start_idx = 0;
            if (padded_size > 0) {
                build_veb(1, m_h, bfs_tree, start_idx);
            }
        }

        inline uint64_t operator()(uint64_t target_rank) const {
            if (target_rank == 0 || target_rank > m_rank(m_v->size())) {
                return m_v->size();
            }

            uint64_t best_val = (uint64_t)-1;
            
            // Extracting raw pointer for maximum speed
            const uint64_t* raw_veb_ptr = m_veb.data();
            search_veb(target_rank, best_val, raw_veb_ptr);

            if (best_val == (uint64_t)-1) {
                best_val = 0; 
            }

            uint64_t block_id     = best_val & 0xFFFFFFFFULL;
            uint64_t current_rank = best_val >> 32;

            // Popcount-based word scan — identical strategy to Eytzinger.
            // Avoids bit-by-bit iteration by counting ones per 64-bit word,
            // then uses __builtin_ctzll to skip to the exact set bit position.
            uint64_t word_idx    = (block_id * m_block_size) / 64;
            uint64_t words_total = (m_v->size() + 63) / 64;
            const uint64_t* raw_data = m_v->data();

            while (word_idx < words_total) {
                uint64_t word = raw_data[word_idx];

                if (t_b == 0) word = ~word;

                uint64_t ones_in_word = __builtin_popcountll(word);

                if (current_rank + ones_in_word >= target_rank) {
                    // The target bit lies within this word.
                    // Use ctzll to skip trailing zeros and land on each set bit.
                    uint64_t needed  = target_rank - current_rank;
                    uint64_t bit_idx = word_idx * 64;

                    while (needed > 0) {
                        uint64_t tz = __builtin_ctzll(word); // skip trailing zeros
                        word    >>= tz;
                        bit_idx  += tz;
                        --needed;
                        if (needed == 0) return bit_idx;
                        word    >>= 1;  // consume the set bit we just found
                        ++bit_idx;
                    }
                } else {
                    current_rank += ones_in_word;
                    ++word_idx;
                }
            }

            return m_v->size();
        }

        void set_vector(const bit_vector* v=nullptr) {
            m_v = v;
        }

        size_type serialize(std::ostream& out, structure_tree_node* v=nullptr, std::string name="") const {
            structure_tree_node* child = structure_tree::add_child(v, name, sdsl::util::class_name(*this));
            size_type written_bytes = 0;
            written_bytes += m_rank.serialize(out, child, "rank_support");
            
            // Custom raw vector serialization
            uint64_t veb_size = m_veb.size();
            written_bytes += sdsl::write_member(veb_size, out, child, "veb_size");
            out.write((char*)m_veb.data(), veb_size * sizeof(uint64_t));
            written_bytes += veb_size * sizeof(uint64_t);

            written_bytes += sdsl::write_member(m_h, out, child, "tree_height");
            written_bytes += sdsl::write_member(m_block_size, out, child, "block_size");
            sdsl::structure_tree::add_size(child, written_bytes);
            return written_bytes;
        }

        void load(std::istream& in) {
            init_jump_tables(); 
            m_rank.load(in, m_v);
            
            uint64_t veb_size = 0;
            sdsl::read_member(veb_size, in);
            m_veb.resize(veb_size);
            in.read((char*)m_veb.data(), veb_size * sizeof(uint64_t));

            sdsl::read_member(m_h, in);
            sdsl::read_member(m_block_size, in);
        }
};

}
#endif