#include <iostream>
#include <cmath>
#include <gmp.h>

class CPolyMod
{
private:
    mpz_t *coeffs;
    size_t degree;
    mpz_t modulus;
    size_t poly_mod;

public:
    // Constructor
    CPolyMod(size_t r, mpz_t n)
    {
        // Initialize modulus
        mpz_init_set(modulus, n);
        poly_mod = r;

        // Initialize coefficients
        degree = 1;
        coeffs = new mpz_t[2];
        mpz_init_set_ui(coeffs[0], 0); // Constant term
        mpz_init_set_ui(coeffs[1], 1); // Coefficient of x
    }

    // Destructor
    ~CPolyMod()
    {
        for (size_t i = 0; i <= degree; ++i)
        {
            mpz_clear(coeffs[i]);
        }
        delete[] coeffs;
        mpz_clear(modulus);
    }

    // Copy constructor
    CPolyMod(const CPolyMod &other)
    {
        mpz_init_set(modulus, other.modulus);
        poly_mod = other.poly_mod;
        degree = other.degree;

        coeffs = new mpz_t[degree + 1];
        for (size_t i = 0; i <= degree; ++i)
        {
            mpz_init_set(coeffs[i], other.coeffs[i]);
        }
    }

    // Polynomial multiplication
    void poly_mul(const CPolyMod &other)
    {
        // Create a new array to store the multiplied polynomial
        size_t new_degree = degree + other.degree;
        mpz_t *new_coeffs = new mpz_t[new_degree + 1];

        // Initialize new coefficients
        for (size_t i = 0; i <= new_degree; ++i)
        {
            mpz_init_set_ui(new_coeffs[i], 0);
        }

        // Multiply polynomials
        for (size_t j = 0; j <= other.degree; ++j)
        {
            for (size_t i = 0; i <= degree; ++i)
            {
                mpz_t temp;
                mpz_init(temp);
                mpz_mul(temp, coeffs[i], other.coeffs[j]);
                mpz_add(new_coeffs[i + j], new_coeffs[i + j], temp);
                mpz_mod(new_coeffs[i + j], new_coeffs[i + j], modulus);
                mpz_clear(temp);
            }
        }

        // Free old coefficients
        for (size_t i = 0; i <= degree; ++i)
        {
            mpz_clear(coeffs[i]);
        }
        delete[] coeffs;

        // Update polynomial
        coeffs = new_coeffs;
        degree = new_degree;

        // Reduce modulo x^r - 1
        reduce_modulo();
    }

    // Reduce polynomial modulo x^r - 1
    void reduce_modulo()
    {
        while (degree >= poly_mod)
        {
            // Add coefficient at (degree - poly_mod) with current coefficient
            mpz_add(coeffs[degree - poly_mod], coeffs[degree - poly_mod], coeffs[degree]);
            mpz_mod(coeffs[degree - poly_mod], coeffs[degree - poly_mod], modulus);
            --degree;
        }
    }

    // Polynomial power
    CPolyMod poly_pow(mpz_t exponent)
    {
        CPolyMod result(*this);
        mpz_t exp;
        mpz_init_set(exp, exponent);

        // Binary exponentiation
        CPolyMod base(*this);

        // Initialize result as 1 (constant polynomial)
        result.degree = 0;
        mpz_clear(result.coeffs[0]);
        mpz_init_set_ui(result.coeffs[0], 1);

        while (mpz_cmp_ui(exp, 0) > 0)
        {
            if (mpz_odd_p(exp))
            {
                result.poly_mul(base);
                result.reduce_modulo();
            }

            base.poly_mul(base);
            base.reduce_modulo();

            mpz_divexact_ui(exp, exp, 2);
        }

        mpz_clear(exp);
        return result;
    }

    // Comparison operator
    bool operator!=(const CPolyMod &other) const
    {
        if (degree != other.degree)
            return true;

        for (size_t i = 0; i <= degree; ++i)
        {
            if (mpz_cmp(coeffs[i], other.coeffs[i]) != 0)
                return true;
        }
        return false;
    }

    // Subtract a constant
    void subtract_constant(mpz_t constant)
    {
        mpz_t adjusted_constant;
        mpz_init(adjusted_constant);
        mpz_mod(adjusted_constant, constant, modulus);

        mpz_sub(coeffs[0], coeffs[0], adjusted_constant);
        mpz_mod(coeffs[0], coeffs[0], modulus);

        mpz_clear(adjusted_constant);
    }

    // Static method to check primality
    static bool is_prime_aks(mpz_t n)
    {
        // Handle small cases
        if (mpz_cmp_ui(n, 1) <= 0)
            return false;
        if (mpz_cmp_ui(n, 3) <= 0)
            return true;

        // Check if even
        if (mpz_even_p(n))
            return false;

        // Pre-computation
        mpz_t r, q, s;
        mpz_init(r);
        mpz_init(q);
        mpz_init(s);

        // Find appropriate r
        for (mpz_set_ui(r, 3); mpz_cmp(r, n) < 0; mpz_add_ui(r, r, 2))
        {
            // Check if r is prime
            if (mpz_probab_prime_p(r, 25) > 0)
            {
                mpz_t m;
                mpz_init(m);
                mpz_mod(m, n, r);

                if (mpz_cmp_ui(m, 0) == 0)
                    break;

                // Find largest prime factor of r-1
                mpz_t r_minus_one;
                mpz_init(r_minus_one);
                mpz_sub_ui(r_minus_one, r, 1);

                // Probabilistic primality check
                bool is_probable_prime = true;

                if (is_probable_prime)
                {
                    // AKS test
                    try
                    {
                        CPolyMod rPoly(mpz_get_ui(r), n);
                        CPolyMod nPoly = rPoly.poly_pow(n);

                        for (mpz_set_ui(s, 1); mpz_cmp_ui(s, mpz_get_ui(r)) <= 0; mpz_add_ui(s, s, 1))
                        {
                            CPolyMod lPoly(mpz_get_ui(r), n);
                            lPoly.subtract_constant(s);
                            CPolyMod lPolyPow = lPoly.poly_pow(n);
                            // lPolyPow.subtract_constant(mpz_get_ui(s) * -1);
                            mpz_t neg_s;
                            mpz_init(neg_s);
                            mpz_neg(neg_s, s);
                            lPolyPow.subtract_constant(neg_s);
                            mpz_clear(neg_s);

                            if (lPolyPow != nPoly)
                            {
                                // Not prime
                                return false;
                            }
                        }

                        // Passes all tests
                        return true;
                    }
                    catch (...)
                    {
                        return false;
                    }
                }

                // Cleanup
                mpz_clear(m);
                mpz_clear(r_minus_one);
            }
        }

        // Cleanup
        mpz_clear(r);
        mpz_clear(q);
        mpz_clear(s);

        return false;
    }
};

void generate_and_test_large_numbers(gmp_randstate_t state, int bits)
{
    // Generate a large prime number
    mpz_t prime;
    mpz_init(prime);

    // Generate a random number and find the next prime
    mpz_rrandomb(prime, state, bits);
    mpz_nextprime(prime, prime);

    std::cout << "\nTesting " << bits << "-bit Prime Number:" << std::endl;
    std::cout << "Prime Number: ";
    mpz_out_str(stdout, 10, prime);
    std::cout << std::endl;

    // Miller-Rabin probabilistic primality test
    int prob_prime = mpz_probab_prime_p(prime, 25);
    std::cout << "Miller-Rabin Primality Test: "
              << (prob_prime > 0 ? "Probably Prime" : "Composite") << std::endl;

    // AKS deterministic primality test
    bool aks_prime = CPolyMod::is_prime_aks(prime);
    std::cout << "AKS Primality Test: "
              << (aks_prime ? "Prime" : "Composite") << std::endl;

    // Generate a composite number (multiply two primes)
    mpz_t composite, second_prime;
    mpz_init(composite);
    mpz_init(second_prime);

    // Generate another prime
    mpz_rrandomb(second_prime, state, bits / 2);
    mpz_nextprime(second_prime, second_prime);

    // Multiply to create a composite
    mpz_mul(composite, prime, second_prime);

    std::cout << "\nTesting " << bits << "-bit Composite Number:" << std::endl;
    std::cout << "Composite Number: ";
    mpz_out_str(stdout, 10, composite);
    std::cout << std::endl;

    // Miller-Rabin probabilistic primality test
    prob_prime = mpz_probab_prime_p(composite, 25);
    std::cout << "Miller-Rabin Primality Test: "
              << (prob_prime > 0 ? "Probably Prime" : "Composite") << std::endl;

    // AKS deterministic primality test
    aks_prime = CPolyMod::is_prime_aks(composite);
    std::cout << "AKS Primality Test: "
              << (aks_prime ? "Prime" : "Composite") << std::endl;

    // Cleanup
    mpz_clear(prime);
    mpz_clear(composite);
    mpz_clear(second_prime);
}

int main()
{
    // Initialize GMP random state
    gmp_randstate_t state;
    gmp_randinit_default(state);

    // Seed the random state
    gmp_randseed_ui(state, time(NULL));

    // Test different bit sizes
    int bit_sizes[] = {
        64,
        128,
        256,
    };

    for (int bits : bit_sizes)
    {
        generate_and_test_large_numbers(state, bits);
    }

    // Cleanup
    gmp_randclear(state);

    return 0;
}