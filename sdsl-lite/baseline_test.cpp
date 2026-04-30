#include <iostream>
#include <sdsl/bit_vectors.hpp>

using namespace std;
using namespace sdsl;

int main() {
    cout << "Testing original SDSL select baseline..." << endl;

    // 1. Create a bit vector of 100 bits, initialized to 0
    bit_vector b(100, 0);

    // 2. Add some 1s manually
    b[10] = 1; // 1st one
    b[25] = 1; // 2nd one
    b[42] = 1; // 3rd one
    b[88] = 1; // 4th one

    // 3. Initialize the standard select structure (this is the baseline!)
    // MCL stands for "Min-Max/Combined Layout", which is SDSL's standard select.
    select_support_mcl<1> baseline_select(&b);

    // 4. Test it! We are looking for the position of the 3rd '1'
    size_t position = baseline_select(3);

    cout << "The 3rd '1' is located at index: " << position << endl;

    if (position == 42) {
        cout << "SUCCESS: The baseline code is working perfectly!" << endl;
    } else {
        cout << "ERROR: Something went wrong." << endl;
    }

    return 0;
}
