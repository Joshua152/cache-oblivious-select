#ifndef INCLUDED_SDSL_SELECT_SUPPORT_VEB
#define INCLUDED_SDSL_SELECT_SUPPORT_VEB

#include <sdsl/int_vector.hpp>

// https://jiahai-feng.github.io/posts/cache-oblivious-algorithms/

namespace sdsl {

// We use the same template parameters as MCL: 
// t_b dictates whether we are indexing 1s or 0s.
template<uint8_t t_b=1, uint8_t t_pat_len=1>
class select_support_veb {
    private:
        const bit_vector* m_v; // Pointer to the raw bit vector
        
        // ==========================================
        // 1. YOUR vEB DATA MEMBERS GO HERE
        // ==========================================
        // You will likely need memory to store the vEB summary arrays, 
        // cluster arrays, min/max values, or however you choose to 
        // physically flatten the vEB tree into memory.
        // sdsl::int_vector<> is highly recommended for these arrays!

    public:
        // ==========================================
        // 2. THE CONSTRUCTOR (The "Setup" Phase)
        // ==========================================
        explicit select_support_veb(const bit_vector* v = nullptr) {
            set_vector(v);
            if (v == nullptr || v->size() == 0) return;
            
            // This is where your heavy lifting happens. 
            // You must scan m_v and build your vEB tree structure here.
            // Be prepared for this to generate millions of cache misses!
            
            // Example skeleton of the logic:
            // for (size_type i = 0; i < m_v->size(); ++i) {
            //     if ((*m_v)[i] == t_b) { 
            //         // insert index 'i' into your vEB structure
            //     }
            // }
        }

        // ==========================================
        // 3. THE QUERY PHASE (What you will profile)
        // ==========================================
        // This is the function Apple Instruments will isolate.
        // It asks: "Find the index of the i-th occurrence of t_b"
        inline uint64_t operator()(uint64_t i) const {
            
            // Your $O(\log \log U)$ search logic goes here.
            // Traverse your vEB summary and cluster arrays to find the answer.
            
            return 0; // Return the actual position in the bit vector
        }

        // ==========================================
        // 4. SDSL MANDATORY BOILERPLATE
        // ==========================================
        
        // Safely update the pointer if the underlying vector moves in memory
        void set_vector(const bit_vector* v=nullptr) {
            m_v = v;
        }

        // Required if you want to save your vEB tree to disk via sdsl::store_to_file
        size_type serialize(std::ostream& out, structure_tree_node* v=nullptr, std::string name="") const {
            structure_tree_node* child = structure_tree::add_child(v, name, sdsl::util::class_name(*this));
            size_type written_bytes = 0;
            // E.g., written_bytes += my_veb_array.serialize(out, child, "veb_array");
            structure_tree::info(child, written_bytes);
            return written_bytes;
        }

        // Required if you want to load your vEB tree from disk via sdsl::load_from_file
        void load(std::istream& in) {
            // E.g., my_veb_array.load(in);
        }
};

} // end namespace sdsl
#endif