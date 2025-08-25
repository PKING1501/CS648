#include <iostream>
#include <vector>
#include <string>
#include <gmp.h>
#include <random>
#include <chrono>
using namespace std;
using namespace std::chrono;

void power_mod_gmp(mpz_t result, const mpz_t base, const mpz_t exponent, const mpz_t modulus)
{
    mpz_powm(result, base, exponent, modulus);
}

bool miller_rabin_test_gmp(const mpz_t n, int k = 40)
{
    if (mpz_cmp_ui(n, 2) == 0 || mpz_cmp_ui(n, 3) == 0)
    {
        return true;
    }

    if (mpz_cmp_ui(n, 2) < 0 || mpz_even_p(n))
    {
        return false;
    }

    mpz_t d, n_minus_1, a, x;
    mpz_init(d);
    mpz_init(n_minus_1);
    mpz_init(a);
    mpz_init(x);

    mpz_sub_ui(n_minus_1, n, 1);

    mpz_set(d, n_minus_1);
    unsigned long r = 0;

    while (mpz_even_p(d))
    {
        mpz_tdiv_q_2exp(d, d, 1);
        r++;
    }

    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, system_clock::now().time_since_epoch().count());

    for (int i = 0; i < k; i++)
    {
        if (mpz_cmp_ui(n, 4) <= 0)
        {
            mpz_clear(d);
            mpz_clear(n_minus_1);
            mpz_clear(a);
            mpz_clear(x);
            gmp_randclear(state);
            return true;
        }

        mpz_sub_ui(a, n, 3);
        mpz_urandomm(a, state, a);
        mpz_add_ui(a, a, 2);

        power_mod_gmp(x, a, d, n);

        if (mpz_cmp_ui(x, 1) == 0 || mpz_cmp(x, n_minus_1) == 0)
        {
            continue;
        }

        bool witness = false;
        for (unsigned long j = 0; j < r - 1; j++)
        {
            mpz_powm_ui(x, x, 2, n);

            if (mpz_cmp_ui(x, 1) == 0)
            {
                mpz_clear(d);
                mpz_clear(n_minus_1);
                mpz_clear(a);
                mpz_clear(x);
                gmp_randclear(state);
                return false;
            }

            if (mpz_cmp(x, n_minus_1) == 0)
            {
                witness = true;
                break;
            }
        }

        if (!witness)
        {
            mpz_clear(d);
            mpz_clear(n_minus_1);
            mpz_clear(a);
            mpz_clear(x);
            gmp_randclear(state);
            return false;
        }
    }

    mpz_clear(d);
    mpz_clear(n_minus_1);
    mpz_clear(a);
    mpz_clear(x);
    gmp_randclear(state);

    return true;
}

bool is_probably_prime_gmp(const string &n_str, int k = 40)
{
    mpz_t n;
    mpz_init(n);
    mpz_set_str(n, n_str.c_str(), 10);

    bool result = miller_rabin_test_gmp(n, k);

    mpz_clear(n);
    return result;
}

string generate_large_prime_gmp(int bits, int k = 40)
{
    mpz_t p;
    mpz_init(p);

    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, system_clock::now().time_since_epoch().count());

    while (true)
    {
        mpz_urandomb(p, state, bits);

        mpz_setbit(p, bits - 1);

        mpz_setbit(p, 0);

        if (miller_rabin_test_gmp(p, k))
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

// int main()
// {
//     vector<string> test_numbers = {"2", "3", "5", "7", "11", "13", "17", "19", "23", "29", "31", "37"};

//     cout << "Testing Miller-Rabin primality test with GMP:" << endl;
//     for (const auto &n : test_numbers)
//     {
//         bool result = is_probably_prime_gmp(n);
//         cout << n << " is prime: " << (result ? "true" : "false") << endl;
//     }

//     cout << "\nTesting some composites:" << endl;
//     vector<string> composites = {"4", "6", "8", "9", "10", "12", "14", "15", "16", "18", "20"};
//     for (const auto &n : composites)
//     {
//         bool result = is_probably_prime_gmp(n);
//         cout << n << " is prime: " << (result ? "true" : "false") << endl;
//     }

//     cout << "\nGenerating a 512-bit prime:" << endl;
//     auto start = high_resolution_clock::now();
//     string prime_512 = generate_large_prime_gmp(512);
//     auto end = high_resolution_clock::now();
//     duration<double> elapsed = end - start;

//     cout << "Generated 512-bit prime: " << prime_512 << endl;
//     cout << "Number of digits: " << prime_512.length() << endl;
//     cout << "Verified prime by Miller-Rabin: " << (is_probably_prime_gmp(prime_512) ? "true" : "false") << endl;
//     cout << "Time taken: " << elapsed.count() << " seconds" << endl;

//     cout << "\nGenerating a 1024-bit prime:" << endl;
//     start = high_resolution_clock::now();
//     string prime_1024 = generate_large_prime_gmp(1024);
//     end = high_resolution_clock::now();
//     elapsed = end - start;

//     cout << "Generated 1024-bit prime: " << prime_1024 << endl;
//     cout << "Number of digits: " << prime_1024.length() << endl;
//     cout << "Verified prime by Miller-Rabin: " << (is_probably_prime_gmp(prime_1024) ? "true" : "false") << endl;
//     cout << "Time taken: " << elapsed.count() << " seconds" << endl;

//     return 0;
// }