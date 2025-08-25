#include <iostream>
#include <vector>
#include <string>
#include <gmp.h>
#include <random>
#include <chrono>
#include <cmath>
using namespace std;
using namespace std::chrono;

// Modular exponentiation using GMP library
void power_mod_gmp(mpz_t result, const mpz_t base, const mpz_t exponent, const mpz_t modulus)
{
    // Core function for modular exponentiation
    // Time complexity: O(log²(n))
    // Uses GMP's efficient multiple-precision arithmetic
    mpz_powm(result, base, exponent, modulus);
}

bool miller_rabin_binary_search(const mpz_t n, int k = 40)
{
    // Handle small prime cases
    if (mpz_cmp_ui(n, 2) == 0 || mpz_cmp_ui(n, 3) == 0)
    {
        return true;
    }

    // Eliminate even numbers and numbers less than 2
    if (mpz_cmp_ui(n, 2) < 0 || mpz_even_p(n))
    {
        return false;
    }

    // Initialize GMP integers
    mpz_t d, n_minus_1, a, x, temp;
    mpz_init(d);
    mpz_init(n_minus_1);
    mpz_init(a);
    mpz_init(x);
    mpz_init(temp);

    // Compute n-1 for further calculations
    mpz_sub_ui(n_minus_1, n, 1);
    mpz_set(d, n_minus_1);

    // Compute bit length and log(log(n))
    // Time complexity: O(log(n))
    unsigned long r = mpz_sizeinbase(n, 2);
    unsigned long log_log_n = log2(r);

    // Initialize random state for base selection
    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, system_clock::now().time_since_epoch().count());

    // Probabilistic primality testing
    // Time complexity of outer loop: O(k)
    for (int i = 0; i < k; i++)
    {
        // Quick check for very small numbers
        if (mpz_cmp_ui(n, 4) <= 0)
        {
            mpz_clear(d);
            mpz_clear(n_minus_1);
            mpz_clear(a);
            mpz_clear(x);
            mpz_clear(temp);
            gmp_randclear(state);
            return true;
        }

        // Randomly select a base between 2 and n-1
        // Time complexity: O(log(n))
        mpz_sub_ui(a, n, 3);
        mpz_urandomm(a, state, a);
        mpz_add_ui(a, a, 2);

        // Initial modular exponentiation
        // Time complexity: O(log²(n))
        power_mod_gmp(x, a, d, n);

        // Quick primality checks
        if (mpz_cmp_ui(x, 1) == 0 || mpz_cmp(x, n_minus_1) == 0)
        {
            continue;
        }

        // Binary search-like reduction
        // Time complexity: O(log(log(n)))
        bool is_probable_prime = false;
        unsigned long max_iterations = log_log_n;
        unsigned long current_exp = 1;

        // Exponential squaring with binary search principles
        // Reduces unnecessary computations
        while (current_exp <= max_iterations)
        {
            // Exponential squaring
            // Time complexity per iteration: O(log²(n))
            mpz_powm_ui(x, x, 1 << current_exp, n);

            // Primality condition checks
            if (mpz_cmp(x, n_minus_1) == 0)
            {
                is_probable_prime = true;
                break;
            }

            if (mpz_cmp_ui(x, 1) == 0)
            {
                break;
            }

            current_exp++;
        }

        // Composite number detection
        if (!is_probable_prime)
        {
            mpz_clear(d);
            mpz_clear(n_minus_1);
            mpz_clear(a);
            mpz_clear(x);
            mpz_clear(temp);
            gmp_randclear(state);
            return false;
        }
    }

    // Clean up GMP resources
    mpz_clear(d);
    mpz_clear(n_minus_1);
    mpz_clear(a);
    mpz_clear(x);
    mpz_clear(temp);
    gmp_randclear(state);

    return true;
}

// Wrapper function for string input
bool is_probably_prime_gmp(const string &n_str, int k = 40)
{
    mpz_t n;
    mpz_init(n);
    mpz_set_str(n, n_str.c_str(), 10);

    bool result = miller_rabin_binary_search(n, k);

    mpz_clear(n);
    return result;
}

// Large prime generation function
string generate_large_prime_gmp(int bits, int k = 40)
{
    mpz_t p;
    mpz_init(p);

    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, system_clock::now().time_since_epoch().count());

    while (true)
    {
        // Generate random number
        mpz_urandomb(p, state, bits);

        // Ensure the number is odd and has the correct bit length
        mpz_setbit(p, bits - 1);
        mpz_setbit(p, 0);

        // Probabilistic primality test
        if (miller_rabin_binary_search(p, k))
        {
            char *str = mpz_get_str(NULL, 10, p);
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
    // Test known primes and composites
    vector<string> test_primes = {"2", "3", "5", "7", "11", "13", "17", "19", "23", "29", "31", "37"};
    vector<string> test_composites = {"4", "6", "8", "9", "10", "12", "14", "15", "16", "18", "20"};

    cout << "Testing Miller-Rabin primality test:\n";
    cout << "Primes:\n";
    for (const auto &prime : test_primes)
    {
        auto start = high_resolution_clock::now();
        bool result = is_probably_prime_gmp(prime);
        auto end = high_resolution_clock::now();
        duration<double, micro> elapsed = end - start;

        cout << prime << " is prime: " << (result ? "true" : "false")
             << " (Time: " << elapsed.count() << " microseconds)\n";
    }

    cout << "\nComposites:\n";
    for (const auto &composite : test_composites)
    {
        auto start = high_resolution_clock::now();
        bool result = is_probably_prime_gmp(composite);
        auto end = high_resolution_clock::now();
        duration<double, micro> elapsed = end - start;

        cout << composite << " is prime: " << (result ? "true" : "false")
             << " (Time: " << elapsed.count() << " microseconds)\n";
    }

    // Generate and test large primes
    cout << "\nGenerating large primes:\n";
    vector<int> prime_bits = {512, 1024, 2048};

    for (int bits : prime_bits)
    {
        auto start = high_resolution_clock::now();
        string large_prime = generate_large_prime_gmp(bits);
        auto end = high_resolution_clock::now();
        duration<double> elapsed = end - start;

        cout << "Generated " << bits << "-bit prime:\n";
        cout << "Number: " << large_prime << "\n";
        cout << "Digits: " << large_prime.length() << "\n";
        cout << "Verified by Miller-Rabin: "
             << (is_probably_prime_gmp(large_prime) ? "true" : "false") << "\n";
        cout << "Time taken: " << elapsed.count() << " seconds\n\n";
    }

    return 0;
}