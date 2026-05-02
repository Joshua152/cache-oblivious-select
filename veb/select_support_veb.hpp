#ifndef INCLUDED_SDSL_SELECT_SUPPORT_VEB
#define INCLUDED_SDSL_SELECT_SUPPORT_VEB

#include <sdsl/int_vector.hpp>
#include <sdsl/rank_support_v.hpp>
#include <vector>
#include <functional> // Required for std::function

namespace sdsl {

template<uint8_t t_b=1, uint8_t t_pat_len=1>
class select_support_veb {
    public:
        // SDSL requires this typedef to exist in your class
        typedef bit_vector::size_type size_type;

    private:
        const bit_vector* m_v; 
        rank_support_v<1> m_rank;
        int_vector<0> m_veb;
        
        uint64_t m_h;
        uint64_t m_block_size;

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

            int h_top = (h + 1) / 2;
            int h_bot = h / 2;

            build_veb(bfs_root, h_top, bfs_tree, veb_idx);

            std::vector<uint64_t> bottom_roots;
            get_bottom_roots(bfs_root, 0, h_top, bottom_roots);

            for (uint64_t root : bottom_roots) {
                build_veb(root, h_bot, bfs_tree, veb_idx);
            }
        }

        uint64_t search_veb(uint64_t target, int veb_idx, int h, uint64_t& best_val) const {
            if (h == 1) {
                uint64_t val = m_veb[veb_idx];
                uint64_t rank = val >> 32;
                
                if (rank < target) {
                    if (best_val == (uint64_t)-1 || val > best_val) {
                        best_val = val;
                    }
                    return 1; 
                } else {
                    return 0; 
                }
            }

            int h_top = (h + 1) / 2;
            int h_bot = h / 2;
            int top_size = (1 << h_top) - 1;
            int bot_size = (1 << h_bot) - 1;

            int k = search_veb(target, veb_idx, h_top, best_val);
            int bot_veb_idx = veb_idx + top_size + k * bot_size;
            int k_bot = search_veb(target, bot_veb_idx, h_bot, best_val);

            return (k << h_bot) | k_bot;
        }

    public:
        explicit select_support_veb(const bit_vector* v = nullptr) {
            set_vector(v);
            if (v == nullptr || v->size() == 0) return;

            m_v = v;
            
            // FIX 1: init_support works in-place and returns void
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
            
            // FIX 2: Replaced auto lambda with C++11 std::function
            std::function<void(int, int, int)> build_bfs = [&](int left, int right, int bfs_idx) {
                if (left > right) return;
                int mid = left + (right - left) / 2;
                bfs_tree[bfs_idx] = sorted_ranks[mid];
                build_bfs(left, mid - 1, bfs_idx * 2);
                build_bfs(mid + 1, right, bfs_idx * 2 + 1);
            };
            build_bfs(0, padded_size - 1, 1);

            m_veb = int_vector<0>(padded_size, 0);
            m_veb.width(64);

            int start_idx = 0;
            if (padded_size > 0) {
                build_veb(1, m_h, bfs_tree, start_idx);
            }
            util::bit_compress(m_veb);
        }

        inline uint64_t operator()(uint64_t target_rank) const {
            if (target_rank == 0 || target_rank > m_rank(m_v->size())) {
                return m_v->size();
            }

            uint64_t best_val = (uint64_t)-1;
            search_veb(target_rank, 0, m_h, best_val);

            if (best_val == (uint64_t)-1) {
                best_val = 0; 
            }

            uint64_t block_id = best_val & 0xFFFFFFFF;
            uint64_t current_rank = best_val >> 32;
            uint64_t idx = block_id * m_block_size;
            
            while (idx < m_v->size()) {
                if ((*m_v)[idx] == t_b) {
                    current_rank++;
                    if (current_rank == target_rank) {
                        return idx;
                    }
                }
                idx++;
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
            written_bytes += m_veb.serialize(out, child, "veb_array");
            written_bytes += sdsl::write_member(m_h, out, child, "tree_height");
            written_bytes += sdsl::write_member(m_block_size, out, child, "block_size");
            
            // FIX 3: Corrected SDSL logging function
            sdsl::structure_tree::add_size(child, written_bytes);
            return written_bytes;
        }

        void load(std::istream& in) {
            m_rank.load(in, m_v);
            m_veb.load(in);
            sdsl::read_member(m_h, in);
            sdsl::read_member(m_block_size, in);
        }
};

} // end namespace sdsl
#endif