#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <gmp.h>
#include <chrono>
#include <iomanip>
#include <stdexcept>

class MillerRabinTester
{
private:
    void power_mod_gmp(mpz_t result, const mpz_t base, const mpz_t exponent, const mpz_t modulus)
    {
        mpz_powm(result, base, exponent, modulus);
    }

    bool miller_rabin_test_gmp(const mpz_t n, int k)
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
        gmp_randseed_ui(state, std::chrono::system_clock::now().time_since_epoch().count());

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

public:
    bool is_probably_prime(unsigned long long n, int k = 40)
    {
        mpz_t mpz_n;
        mpz_init_set_ui(mpz_n, n);
        bool result = miller_rabin_test_gmp(mpz_n, k);
        mpz_clear(mpz_n);
        return result;
    }

    void run_primality_test(const std::string &output_file)
    {
        std::ofstream outfile(output_file, std::ios::app);
        if (!outfile)
        {
            throw std::runtime_error("Unable to open output file");
        }

        for (unsigned long long n = 2; n <= 100; ++n)
        {
            auto start_time = std::chrono::high_resolution_clock::now();

            bool is_prime = is_probably_prime(n);

            auto end_time = std::chrono::high_resolution_clock::now();
            double time_taken = std::chrono::duration<double, std::milli>(end_time - start_time).count();

            auto now = std::chrono::system_clock::now();
            auto timestamp = std::chrono::system_clock::to_time_t(now);

            outfile << std::put_time(std::localtime(&timestamp), "%Y-%m-%d %H:%M:%S")
                    << "," << n
                    << "," << time_taken
                    << "," << (is_prime ? "Prime" : "Composite")
                    << std::endl;

            if (n % 1000000 == 0)
            {
                outfile.flush();
                std::cout << "Processed up to " << n << " numbers" << std::endl;
            }
        }

        outfile.close();
    }
};

int main()
{
    try
    {
        MillerRabinTester tester;
        std::string output_file = "primality_test_results.csv";

        // Write CSV header
        std::ofstream outfile(output_file, std::ios::app);
        outfile << "Timestamp,Number,Time_Taken,Primality\n";
        outfile.close();

        std::cout << "Starting primality test..." << std::endl;
        auto start = std::chrono::high_resolution_clock::now();

        tester.run_primality_test(output_file);

        auto end = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> elapsed = end - start;

        std::cout << "Primality test completed." << std::endl;
        std::cout << "Total time taken: " << elapsed.count() / 3600 << " hours" << std::endl;
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}