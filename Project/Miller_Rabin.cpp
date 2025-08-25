#include <iostream>
#include <vector>
#include <string>
#include <gmp.h>
#include <random>
#include <chrono>
using namespace std;
using namespace std::chrono;

// Compute (base^exponent) % modulus using GMP
void power_mod_gmp(mpz_t result, const mpz_t base, const mpz_t exponent, const mpz_t modulus)
{
    mpz_powm(result, base, exponent, modulus); // Efficient modular exponentiation
}

// Miller-Rabin primality test using GMP
bool miller_rabin_test_gmp(const mpz_t n, int k = 40)
{
    // Handle base cases
    if (mpz_cmp_ui(n, 2) == 0 || mpz_cmp_ui(n, 3) == 0)
        return true;
    if (mpz_cmp_ui(n, 2) < 0 || mpz_even_p(n))
        return false;

    // Decompose (n-1) into (2^r) * d
    mpz_t d, n_minus_1, a, x;
    mpz_init(d);
    mpz_init(n_minus_1);
    mpz_init(a);
    mpz_init(x);

    mpz_sub_ui(n_minus_1, n, 1); // n_minus_1 = n - 1
    mpz_set(d, n_minus_1);

    unsigned long r = 0;
    while (mpz_even_p(d)) // while d is even
    {
        mpz_tdiv_q_2exp(d, d, 1); // divide d by 2
        r++;
    }

    // Initialize random state for witness generation
    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, system_clock::now().time_since_epoch().count());

    // Perform k iterations
    for (int i = 0; i < k; i++)
    {
        // Generate a random witness 'a' in [2, n-2]
        mpz_sub_ui(a, n, 3);             // a = n - 3
        mpz_urandomm(a, state, a);      // a ∈ [0, n-4]
        mpz_add_ui(a, a, 2);            // a ∈ [2, n-2]

        power_mod_gmp(x, a, d, n); // x = a^d % n

        // Check if x ≡ 1 or x ≡ n-1
        if (mpz_cmp_ui(x, 1) == 0 || mpz_cmp(x, n_minus_1) == 0)
            continue;

        bool witness = false;

        // Repeat r-1 times: square x and check if x ≡ n-1
        for (unsigned long j = 0; j < r - 1; j++)
        {
            mpz_powm_ui(x, x, 2, n); // x = x^2 % n

            if (mpz_cmp_ui(x, 1) == 0) // Definitely composite
            {
                mpz_clear(d); mpz_clear(n_minus_1); mpz_clear(a); mpz_clear(x); gmp_randclear(state);
                return false;
            }

            if (mpz_cmp(x, n_minus_1) == 0) // Probably prime
            {
                witness = true;
                break;
            }
        }

        if (!witness) // Failed all tests: composite
        {
            mpz_clear(d); mpz_clear(n_minus_1); mpz_clear(a); mpz_clear(x); gmp_randclear(state);
            return false;
        }
    }

    // Clean up
    mpz_clear(d); mpz_clear(n_minus_1); mpz_clear(a); mpz_clear(x); gmp_randclear(state);

    return true; // Probably prime
}

// Wrapper: takes string input and checks if it's probably prime
bool is_probably_prime_gmp(const string &n_str, int k = 40)
{
    mpz_t n;
    mpz_init(n);
    mpz_set_str(n, n_str.c_str(), 10); // Convert string to mpz_t

    bool result = miller_rabin_test_gmp(n, k); // Run test

    mpz_clear(n);
    return result;
}

// Generates a large prime number with the specified bit length using Miller-Rabin
string generate_large_prime_gmp(int bits, int k = 40)
{
    mpz_t p;
    mpz_init(p);

    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, system_clock::now().time_since_epoch().count());

    while (true)
    {
        // Generate random number of 'bits' length
        mpz_urandomb(p, state, bits);

        // Ensure MSB and LSB are set to get exact bit length and odd number
        mpz_setbit(p, bits - 1); // Set MSB
        mpz_setbit(p, 0);        // Set LSB

        // Check primality
        if (miller_rabin_test_gmp(p, k))
        {
            char *str = mpz_get_str(NULL, 10, p); // Convert mpz to string
            string result(str);
            free(str);

            mpz_clear(p);
            gmp_randclear(state);
            return result;
        }
    }
}

int main()
{
    // Test known small primes
    vector<string> test_numbers = {"2", "3", "5", "7", "11", "13", "17", "19", "23", "29", "31", "37"};
    cout << "Testing Miller-Rabin primality test with GMP:" << endl;
    for (const auto &n : test_numbers)
    {
        bool result = is_probably_prime_gmp(n);
        cout << n << " is prime: " << (result ? "true" : "false") << endl;
    }

    // Test small composite numbers
    cout << "\nTesting some composites:" << endl;
    vector<string> composites = {"4", "6", "8", "9", "10", "12", "14", "15", "16", "18", "20"};
    for (const auto &n : composites)
    {
        bool result = is_probably_prime_gmp(n);
        cout << n << " is prime: " << (result ? "true" : "false") << endl;
    }

    // Generate and test a 512-bit prime
    cout << "\nGenerating a 512-bit prime:" << endl;
    auto start = high_resolution_clock::now();
    string prime_512 = generate_large_prime_gmp(512);
    auto end = high_resolution_clock::now();
    duration<double> elapsed = end - start;

    cout << "Generated 512-bit prime: " << prime_512 << endl;
    cout << "Number of digits: " << prime_512.length() << endl;
    cout << "Verified prime by Miller-Rabin: " << (is_probably_prime_gmp(prime_512) ? "true" : "false") << endl;
    cout << "Time taken: " << elapsed.count() << " seconds" << endl;

    // Generate and test a 2000-bit prime
    cout << "\nGenerating a 2000-bit prime:" << endl;
    start = high_resolution_clock::now();
    string prime_2000 = generate_large_prime_gmp(2000);
    end = high_resolution_clock::now();
    elapsed = end - start;

    cout << "Generated 1024-bit prime: " << prime_1024 << endl;
    cout << "Number of digits: " << prime_1024.length() << endl;
    cout << "Verified prime by Miller-Rabin: " << (is_probably_prime_gmp(prime_1024) ? "true" : "false") << endl;
    cout << "Time taken: " << elapsed.count() << " seconds" << endl;

    // Test a specific large number (10^19 + 51)
    cout << "\nTesting Miller-Rabin for (10^19 + 51):" << endl;
    string large_num = "10000000000000000051"; // Known large prime

    start = high_resolution_clock::now();
    bool is_prime = is_probably_prime_gmp(large_num);
    end = high_resolution_clock::now();
    elapsed = end - start;

    cout << "Number: " << large_num << endl;
    cout << "Is prime: " << (is_prime ? "true" : "false") << endl;
    cout << "Time taken: " << elapsed.count() << " seconds" << endl;

    return 0;
}
