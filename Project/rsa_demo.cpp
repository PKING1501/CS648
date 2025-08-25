#include <iostream>
#include <string>
#include <vector>
#include <chrono>
#include <iomanip>
#include <gmp.h>
using namespace std;
extern bool miller_rabin_test_gmp(const mpz_t n, int k);
extern string generate_large_prime_gmp(int bits, int k);
extern bool is_probably_prime_gmp(const string &n_str, int k);

// Utility function to convert a string to an mpz_t number
void str_to_mpz(mpz_t result, const string &str)
{
    mpz_set_str(result, str.c_str(), 10);
}

// RSA key generation function
void generate_rsa_keys(mpz_t n, mpz_t e, mpz_t d, int bits)
{
    mpz_t p, q, phi_n, gcd, temp;
    mpz_init(p);
    mpz_init(q);
    mpz_init(phi_n);
    mpz_init(gcd);
    mpz_init(temp);

    string p_str = generate_large_prime_gmp(bits / 2, 40);
    string q_str = generate_large_prime_gmp(bits / 2, 40);

    str_to_mpz(p, p_str);
    str_to_mpz(q, q_str);

    mpz_mul(n, p, q);

    mpz_sub_ui(p, p, 1);
    mpz_sub_ui(q, q, 1);
    mpz_mul(phi_n, p, q);

    mpz_set_ui(e, 65537);

    mpz_invert(d, e, phi_n);

    mpz_clear(p);
    mpz_clear(q);
    mpz_clear(phi_n);
    mpz_clear(gcd);
    mpz_clear(temp);
}

void rsa_encrypt(mpz_t ciphertext, const mpz_t message, const mpz_t e, const mpz_t n)
{
    mpz_powm(ciphertext, message, e, n);
}

void rsa_decrypt(mpz_t plaintext, const mpz_t ciphertext, const mpz_t d, const mpz_t n)
{
    mpz_powm(plaintext, ciphertext, d, n);
}

void text_to_mpz(mpz_t result, const string &text)
{
    mpz_set_ui(result, 0);
    mpz_t base, temp;
    mpz_init(base);
    mpz_init(temp);
    mpz_set_ui(base, 256);

    for (char c : text)
    {
        mpz_mul(result, result, base);
        mpz_add_ui(result, result, (unsigned char)c);
    }

    mpz_clear(base);
    mpz_clear(temp);
}

string mpz_to_text(const mpz_t number)
{
    mpz_t quotient, remainder, base;
    mpz_init(quotient);
    mpz_init(remainder);
    mpz_init(base);
    mpz_set_ui(base, 256);
    mpz_set(quotient, number);

    string result;
    while (mpz_cmp_ui(quotient, 0) > 0)
    {
        mpz_fdiv_qr(quotient, remainder, quotient, base);
        result = (char)mpz_get_ui(remainder) + result;
    }

    mpz_clear(quotient);
    mpz_clear(remainder);
    mpz_clear(base);

    return result;
}

void benchmark_rsa()
{
    vector<int> key_sizes = {512, 1024, 2048, 3072};

    cout << "RSA Cryptography Benchmark" << endl;
    cout << "Key Size | Key Gen Time | Encryption Time | Decryption Time" << endl;
    cout << string(65, '-') << endl;

    for (int bits : key_sizes)
    {
        mpz_t n, e, d, message, ciphertext, decrypted;
        mpz_init(n);
        mpz_init(e);
        mpz_init(d);
        mpz_init(message);
        mpz_init(ciphertext);
        mpz_init(decrypted);

        mpz_set_ui(message, 12345);

        auto start_time = chrono::high_resolution_clock::now();
        generate_rsa_keys(n, e, d, bits);
        auto end_time = chrono::high_resolution_clock::now();
        double keygen_time = chrono::duration<double>(end_time - start_time).count();

        start_time = chrono::high_resolution_clock::now();
        rsa_encrypt(ciphertext, message, e, n);
        end_time = chrono::high_resolution_clock::now();
        double encrypt_time = chrono::duration<double>(end_time - start_time).count();

        start_time = chrono::high_resolution_clock::now();
        rsa_decrypt(decrypted, ciphertext, d, n);
        end_time = chrono::high_resolution_clock::now();
        double decrypt_time = chrono::duration<double>(end_time - start_time).count();

        cout << setw(8) << bits << " | "
             << setw(12) << fixed << setprecision(6) << keygen_time << "s | "
             << setw(14) << fixed << setprecision(6) << encrypt_time << "s | "
             << setw(14) << fixed << setprecision(6) << decrypt_time << "s"
             << endl;

        mpz_clear(n);
        mpz_clear(e);
        mpz_clear(d);
        mpz_clear(message);
        mpz_clear(ciphertext);
        mpz_clear(decrypted);
    }
}

void demonstrate_rsa_text()
{
    cout << "\nRSA Text Encryption/Decryption Demonstration" << endl;
    cout << string(50, '=') << endl;

    mpz_t n, e, d, message, ciphertext, decrypted;
    mpz_init(n);
    mpz_init(e);
    mpz_init(d);
    mpz_init(message);
    mpz_init(ciphertext);
    mpz_init(decrypted);

    cout << "Generating 1024-bit RSA keys..." << endl;
    generate_rsa_keys(n, e, d, 1024);

    char *n_str = mpz_get_str(NULL, 10, n);
    int modulus_digits = strlen(n_str);
    free(n_str);

    cout << "Key generation complete!" << endl;
    cout << "Modulus size: " << modulus_digits << " decimal digits" << endl;

    int max_bytes = modulus_digits / 3;

    cout << "Maximum message length: ~" << max_bytes << " characters" << endl;

    string text_message = "This is a demonstration of RSA encryption using large prime numbers.";
    if (text_message.length() > max_bytes)
    {
        text_message = text_message.substr(0, max_bytes);
        cout << "Message truncated to fit modulus size." << endl;
    }

    cout << "\nOriginal message: \"" << text_message << "\"" << endl;

    text_to_mpz(message, text_message);

    // Encrypt
    cout << "Encrypting..." << endl;
    rsa_encrypt(ciphertext, message, e, n);

    char *cipher_str = mpz_get_str(NULL, 10, ciphertext);
    string cipher_display = string(cipher_str);
    free(cipher_str);

    cout << "Ciphertext: " << cipher_display.substr(0, 10) << "..."
         << cipher_display.substr(cipher_display.length() - 10) << endl;

    cout << "Decrypting..." << endl;
    rsa_decrypt(decrypted, ciphertext, d, n);

    string decrypted_text = mpz_to_text(decrypted);
    cout << "Decrypted message: \"" << decrypted_text << "\"" << endl;

    if (decrypted_text == text_message)
    {
        cout << "✓ Decryption successful! Original and decrypted messages match." << endl;
    }
    else
    {
        cout << "✗ Decryption failed! Messages don't match." << endl;
    }

    mpz_clear(n);
    mpz_clear(e);
    mpz_clear(d);
    mpz_clear(message);
    mpz_clear(ciphertext);
    mpz_clear(decrypted);
}

void analyze_prime_generation_impact()
{
    cout << "\nAnalyzing Prime Generation Impact on RSA Key Generation" << endl;
    cout << string(60, '=') << endl;

    vector<int> key_sizes = {512, 1024, 2048};
    vector<int> witness_counts = {5, 10, 20, 40};

    for (int bits : key_sizes)
    {
        cout << "\nRSA " << bits << "-bit key generation:" << endl;
        cout << "Witnesses | Prime Gen Time (p) | Prime Gen Time (q) | Total Key Gen Time" << endl;
        cout << string(70, '-') << endl;

        for (int k : witness_counts)
        {
            auto start_total = chrono::high_resolution_clock::now();

            auto start_p = chrono::high_resolution_clock::now();
            string p_str = generate_large_prime_gmp(bits / 2, k);
            auto end_p = chrono::high_resolution_clock::now();
            double p_time = chrono::duration<double>(end_p - start_p).count();

            auto start_q = chrono::high_resolution_clock::now();
            string q_str = generate_large_prime_gmp(bits / 2, k);
            auto end_q = chrono::high_resolution_clock::now();
            double q_time = chrono::duration<double>(end_q - start_q).count();

            mpz_t p, q, n, e, d, phi_n;
            mpz_init(p);
            mpz_init(q);
            mpz_init(n);
            mpz_init(e);
            mpz_init(d);
            mpz_init(phi_n);

            str_to_mpz(p, p_str);
            str_to_mpz(q, q_str);

            mpz_mul(n, p, q);

            mpz_sub_ui(p, p, 1);
            mpz_sub_ui(q, q, 1);
            mpz_mul(phi_n, p, q);

            mpz_set_ui(e, 65537);
            mpz_invert(d, e, phi_n);

            auto end_total = chrono::high_resolution_clock::now();
            double total_time = chrono::duration<double>(end_total - start_total).count();

            cout << setw(9) << k << " | "
                 << setw(17) << fixed << setprecision(6) << p_time << "s | "
                 << setw(17) << fixed << setprecision(6) << q_time << "s | "
                 << setw(17) << fixed << setprecision(6) << total_time << "s"
                 << endl;

            mpz_clear(p);
            mpz_clear(q);
            mpz_clear(n);
            mpz_clear(e);
            mpz_clear(d);
            mpz_clear(phi_n);
        }
    }
}

int main()
{
    cout << "Prime Number Applications in Cryptography" << endl;
    cout << "=======================================" << endl;

    benchmark_rsa();

    demonstrate_rsa_text();

    analyze_prime_generation_impact();

    return 0;
}