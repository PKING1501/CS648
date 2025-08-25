#include <iostream>
#include <chrono>
#include <vector>
#include <string>
#include <iomanip>
#include <gmp.h>

using namespace std;

extern bool miller_rabin_test_gmp(const mpz_t n, int k);
extern string generate_large_prime_gmp(int bits, int k);
extern bool is_probably_prime_gmp(const string &n_str, int k);

bool is_probably_prime(const mpz_t n, int k = 10)
{
    return miller_rabin_test_gmp(n, k);
}

int get_decimal_digits(const mpz_t n)
{
    char *str = mpz_get_str(NULL, 10, n);
    int length = strlen(str);
    free(str);
    return length;
}

string get_first_digits(const mpz_t n, int count)
{
    char *str = mpz_get_str(NULL, 10, n);
    string result(str, min(count, (int)strlen(str)));
    free(str);
    return result;
}

string get_last_digits(const mpz_t n, int count)
{
    char *str = mpz_get_str(NULL, 10, n);
    size_t len = strlen(str);
    string result = string(str + max(0, (int)len - count), min(count, (int)len));
    free(str);
    return result;
}

int main()
{
    vector<int> bit_sizes = {512, 1024, 2048, 3072, 4096};

    cout << "Testing very large prime numbers:" << endl;
    cout << "Bit Size | # of Digits | Generation Time | Verification Time | First 10 digits | Last 10 digits" << endl;
    cout << string(90, '-') << endl;

    for (int bits : bit_sizes)
    {
        auto start_time = chrono::high_resolution_clock::now();
        string prime_str = generate_large_prime_gmp(bits, 40);
        auto end_time = chrono::high_resolution_clock::now();
        double gen_time = chrono::duration<double>(end_time - start_time).count();

        mpz_t prime;
        mpz_init(prime);
        mpz_set_str(prime, prime_str.c_str(), 10);

        start_time = chrono::high_resolution_clock::now();
        bool is_prime = is_probably_prime(prime);
        end_time = chrono::high_resolution_clock::now();
        double verify_time = chrono::duration<double>(end_time - start_time).count();

        int digits = get_decimal_digits(prime);

        string first_10 = get_first_digits(prime, 10);
        string last_10 = get_last_digits(prime, 10);

        cout << setw(8) << bits << " | "
             << setw(10) << digits << " | "
             << setw(14) << fixed << setprecision(4) << gen_time << "s | "
             << setw(16) << fixed << setprecision(4) << verify_time << "s | "
             << first_10 << "... | ..." << last_10 << endl;

        mpz_clear(prime);
    }

    cout << "\nGenerating a 4096-bit prime (approximately 1234 decimal digits)..." << endl;
    auto start_time = chrono::high_resolution_clock::now();
    string huge_prime_str = generate_large_prime_gmp(4096, 40);
    auto end_time = chrono::high_resolution_clock::now();
    double gen_time = chrono::duration<double>(end_time - start_time).count();

    mpz_t huge_prime;
    mpz_init(huge_prime);
    mpz_set_str(huge_prime, huge_prime_str.c_str(), 10);

    int digits = get_decimal_digits(huge_prime);
    string first_50 = get_first_digits(huge_prime, 50);
    string last_50 = get_last_digits(huge_prime, 50);

    cout << "Generation time: " << gen_time << " seconds" << endl;
    cout << "Number of decimal digits: " << digits << endl;
    cout << "First 50 digits: " << first_50 << "..." << endl;
    cout << "Last 50 digits: ..." << last_50 << endl;

    cout << "\nTesting verification time with different witness counts:" << endl;
    cout << "Witnesses | Verification Time (s)" << endl;
    cout << string(30, '-') << endl;

    for (int k : {5, 10, 20, 40, 80})
    {
        start_time = chrono::high_resolution_clock::now();
        miller_rabin_test_gmp(huge_prime, k);
        end_time = chrono::high_resolution_clock::now();
        double verify_time = chrono::duration<double>(end_time - start_time).count();

        cout << setw(9) << k << " | "
             << fixed << setprecision(6) << verify_time << "s" << endl;
    }

    mpz_clear(huge_prime);
    return 0;
}