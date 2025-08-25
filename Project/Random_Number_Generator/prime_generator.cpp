#include <iostream>
#include <gmp.h>
#include <random>
#include <chrono>

using namespace std;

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
    mpz_inits(d, n_minus_1, a, x, NULL);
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
    gmp_randseed_ui(state, chrono::system_clock::now().time_since_epoch().count());

    for (int i = 0; i < k; i++)
    {
        mpz_urandomm(a, state, n);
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
                mpz_clears(d, n_minus_1, a, x, NULL);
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
            mpz_clears(d, n_minus_1, a, x, NULL);
            gmp_randclear(state);
            return false;
        }
    }

    mpz_clears(d, n_minus_1, a, x, NULL);
    gmp_randclear(state);
    return true;
}

bool is_prime_deterministic(const mpz_t n)
{
    return mpz_probab_prime_p(n, 50) > 0;
}

void generate_large_prime(mpz_t prime, int bits, int &attempts, double &total_time_ms)
{
    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, chrono::system_clock::now().time_since_epoch().count());

    mpz_t lower_bound, upper_bound;
    mpz_inits(lower_bound, upper_bound, NULL);
    mpz_ui_pow_ui(lower_bound, 2, bits - 1);
    mpz_ui_pow_ui(upper_bound, 2, bits);

    attempts = 0;
    auto start_time = chrono::high_resolution_clock::now(); // Start timer

    do
    {
        attempts++;
        mpz_urandomb(prime, state, bits);
        mpz_add(prime, prime, lower_bound);
    } while (!miller_rabin_test_gmp(prime, 40) || !is_prime_deterministic(prime));

    auto end_time = chrono::high_resolution_clock::now();                           // End timer
    total_time_ms = chrono::duration<double, milli>(end_time - start_time).count(); // Convert to milliseconds

    gmp_randclear(state);
    mpz_clears(lower_bound, upper_bound, NULL);
}

int main()
{
    int bits;
    cout << "Enter the number of bits: ";
    cin >> bits;

    mpz_t prime;
    mpz_init(prime);

    int attempts;
    double total_time_ms;

    generate_large_prime(prime, bits, attempts, total_time_ms);

    cout << "Generated Prime: ";
    mpz_out_str(stdout, 10, prime);
    cout << "\nAttempts taken: " << attempts;
    cout << "\nTotal time taken: " << total_time_ms << " ms";
    cout << "\nAverage time per attempt: " << (total_time_ms / attempts) << " ms" << endl;

    mpz_clear(prime);
    return 0;
}
