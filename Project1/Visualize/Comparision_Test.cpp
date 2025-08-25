#include <iostream>
#include <vector>
#include <iomanip>
#include <chrono>
#include <string>
#include <cmath>
#include <stdexcept>
#include <gmp.h>
using namespace std;

extern bool miller_rabin_test_gmp(const mpz_t n, int k);
extern bool aksPrimalityTest(long long n);

void to_mpz(mpz_t result, long long n)
{
    mpz_init_set_si(result, n);
}

bool is_probably_prime(long long n)
{
    mpz_t n_mpz;
    to_mpz(n_mpz, n);
    bool result = miller_rabin_test_gmp(n_mpz, 40);
    mpz_clear(n_mpz);
    return result;
}

void run_comparison_test(long long max_n = 100)
{
    cout << "Comparing AKS and Miller-Rabin for primes up to " << max_n << endl;
    cout << "Number | AKS Result | AKS Time | M-R Result | M-R Time" << endl;
    cout << string(60, '-') << endl;

    for (long long n = 2; n <= max_n; n++)
    {
        auto start_time = chrono::high_resolution_clock::now();
        string aks_status;
        bool aks_result;

        try
        {
            aks_result = aksPrimalityTest(n);
            aks_status = aks_result ? "true" : "false";
        }
        catch (const exception &e)
        {
            aks_status = "ERROR";
        }

        auto aks_end_time = chrono::high_resolution_clock::now();
        chrono::duration<double> aks_duration = aks_end_time - start_time;
        double aks_time = aks_duration.count();

        start_time = chrono::high_resolution_clock::now();
        bool mr_result = is_probably_prime(n);
        auto mr_end_time = chrono::high_resolution_clock::now();
        chrono::duration<double> mr_duration = mr_end_time - start_time;
        double mr_time = mr_duration.count();

        cout << setw(6) << n << " | ";
        cout << setw(10) << aks_status << " | ";
        cout << fixed << setprecision(6) << aks_time << "s | ";
        cout << setw(10) << (mr_result ? "true" : "false") << " | ";
        cout << fixed << setprecision(6) << mr_time << "s" << endl;
    }
}

void compare_specific_numbers()
{
    vector<long long> test_numbers = {11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71};

    cout << "\nComparing AKS and Miller-Rabin for specific primes:" << endl;
    cout << "Number | AKS Result | AKS Time | M-R Result | M-R Time" << endl;
    cout << string(60, '-') << endl;

    for (long long n : test_numbers)
    {
        auto start_time = chrono::high_resolution_clock::now();
        bool aks_result = aksPrimalityTest(n);
        auto aks_end_time = chrono::high_resolution_clock::now();
        chrono::duration<double> aks_duration = aks_end_time - start_time;
        double aks_time = aks_duration.count();

        start_time = chrono::high_resolution_clock::now();
        bool mr_result = is_probably_prime(n);
        auto mr_end_time = chrono::high_resolution_clock::now();
        chrono::duration<double> mr_duration = mr_end_time - start_time;
        double mr_time = mr_duration.count();

        cout << setw(6) << n << " | ";
        cout << setw(10) << (aks_result ? "true" : "false") << " | ";
        cout << fixed << setprecision(6) << aks_time << "s | ";
        cout << setw(10) << (mr_result ? "true" : "false") << " | ";
        cout << fixed << setprecision(6) << mr_time << "s" << endl;
    }
}

void compare_medium_primes()
{
    vector<long long> medium_primes = {101, 211, 307, 401, 503, 601, 701, 809, 907, 1009};

    cout << "\nComparing AKS and Miller-Rabin for medium-sized primes:" << endl;
    cout << "Number | AKS Result | AKS Time | M-R Result | M-R Time | Time Ratio" << endl;
    cout << string(75, '-') << endl;

    for (long long n : medium_primes)
    {
        auto start_time = chrono::high_resolution_clock::now();
        string aks_status;
        double aks_time;

        try
        {
            bool aks_result = aksPrimalityTest(n);
            aks_status = aks_result ? "true" : "false";
            auto aks_end_time = chrono::high_resolution_clock::now();
            chrono::duration<double> aks_duration = aks_end_time - start_time;
            aks_time = aks_duration.count();
        }
        catch (const exception &e)
        {
            auto aks_end_time = chrono::high_resolution_clock::now();
            chrono::duration<double> aks_duration = aks_end_time - start_time;
            aks_time = aks_duration.count();
            aks_status = "ERROR";
        }

        start_time = chrono::high_resolution_clock::now();
        bool mr_result = is_probably_prime(n);
        auto mr_end_time = chrono::high_resolution_clock::now();
        chrono::duration<double> mr_duration = mr_end_time - start_time;
        double mr_time = mr_duration.count();

        double time_ratio = mr_time > 0 ? aks_time / mr_time : numeric_limits<double>::infinity();

        cout << setw(6) << n << " | ";
        cout << setw(10) << aks_status << " | ";
        cout << fixed << setprecision(6) << aks_time << "s | ";
        cout << setw(10) << (mr_result ? "true" : "false") << " | ";
        cout << fixed << setprecision(6) << mr_time << "s | ";
        cout << fixed << setprecision(2) << time_ratio << "x" << endl;
    }
}

int main()
{
    cout << "Running algorithm comparison tests..." << endl;

    run_comparison_test(50);

    compare_specific_numbers();

    compare_medium_primes();

    return 0;
}