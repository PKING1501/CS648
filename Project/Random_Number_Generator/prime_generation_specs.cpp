#include <iostream>
#include <fstream>
#include <gmp.h>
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

    mpz_t lower_bound;
    mpz_init(lower_bound);
    mpz_ui_pow_ui(lower_bound, 2, bits - 1);

    attempts = 0;
    auto start_time = chrono::high_resolution_clock::now();

    do
    {
        attempts++;
        mpz_urandomb(prime, state, bits);
        mpz_add(prime, prime, lower_bound);
    } while (!miller_rabin_test_gmp(prime, 40) || !is_prime_deterministic(prime));

    auto end_time = chrono::high_resolution_clock::now();
    total_time_ms = chrono::duration<double, milli>(end_time - start_time).count();

    gmp_randclear(state);
    mpz_clear(lower_bound);
}

void run_experiment(int bits, int num_trials, ofstream &outfile)
{
    long long total_attempts = 0;
    double total_time = 0.0;

    for (int i = 0; i < num_trials; i++)
    {
        mpz_t prime;
        mpz_init(prime);

        int attempts;
        double time_taken;

        generate_large_prime(prime, bits, attempts, time_taken);

        total_attempts += attempts;
        total_time += time_taken;

        mpz_clear(prime);

        if ((i + 1) % (num_trials / 10) == 0) // Progress update every 10% completion
        {
            cout << "Progress [" << bits << " bits]: " << (i + 1) << "/" << num_trials << " trials done.\n";
        }
    }

    double avg_attempts = (double)total_attempts / num_trials;
    double avg_time = total_time / num_trials;

    cout << "Results for " << bits << " bits:\n";
    cout << "  Average Attempts: " << avg_attempts << "\n";
    cout << "  Average Time: " << avg_time << " ms\n";

    // Write results to file
    outfile << bits << " " << avg_attempts << " " << avg_time << endl;
}

int main()
{
    int num_trials = 100000;
    ofstream outfile("prime_generation_results.txt");

    if (!outfile)
    {
        cerr << "Error: Could not open file for writing results.\n";
        return 1;
    }

    cout << "Running experiments for prime generation...\n";
    outfile << "Bits Expected_Attempts Average_Time_ms\n";

    for (int bits = 2; bits <= 256; bits *= 2)
    {
        run_experiment(bits, num_trials, outfile);
    }

    outfile.close();
    cout << "All experiments completed. Results saved in 'prime_generation_results.txt'\n";
    return 0;
}
