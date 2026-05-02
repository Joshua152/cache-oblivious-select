#include <iostream>
#include <sdsl/bit_vectors.hpp>
#include <sdsl/select_support_mcl.hpp>
// #include "select_support_binary_search.hpp"
// #include "select_support_veb_jump.hpp"
#include "select_support_eytzinger.hpp"

using namespace std;
using namespace sdsl;

int main() {
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
#endif

    cout << "Setting up benchmark..." << endl;

    // We store rank in 32 bits so can't have more than 2^32 - 1 set bits
    size_t num_bits = 1000000000;
    bit_vector b(num_bits, 0);

    mt19937 gen(42);
    bernoulli_distribution coin_flip(0.01);
    for (size_t i = 0; i < num_bits; i++) {
        if (coin_flip(gen)) {
            b[i] = 1;
        }
    }

    // select_support_binary_search baseline_select(&b);
    // select_support_mcl<1> baseline_select(&b);
    // select_support_veb<> baseline_select(&b);
    select_support_eytzinger<> baseline_select(&b);
    uint64_t total_ones = util::cnt_one_bits(b);

    int num_queries = 1000000;
    vector<uint64_t> queries(num_queries);
    uniform_int_distribution<uint64_t> query_dist(1, total_ones);

    for (int i = 0; i < num_queries; i++) {
        queries[i] = query_dist(gen);
    }

    cout << "Setup complete. Starting benchmark..." << endl;

    // ==========================================
    // START PROFILING HERE
    // ==========================================
    auto start_time = chrono::high_resolution_clock::now();

    uint64_t black_hole_sum = 0; // Prevents compiler from deleting our loop

    for (int i = 0; i < num_queries; ++i) {
        black_hole_sum += baseline_select(queries[i]);
    }

    auto end_time = chrono::high_resolution_clock::now();
    // ==========================================
    // END PROFILING HERE
    // ==========================================

    chrono::duration<double, std::milli> duration = end_time - start_time;
    
    // Print the sum so the compiler is forced to compute it
    cout << "Sanity check sum: " << black_hole_sum << endl; 
    cout << "Total time for " << num_queries << " queries: " << duration.count() << " ms" << endl;
    cout << "Average time per query: " << (duration.count() * 1000000.0) / num_queries << " nanoseconds" << endl;

    return 0;
}