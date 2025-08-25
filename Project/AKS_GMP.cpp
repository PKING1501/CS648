#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <math.h>
#include <time.h>

// Function to compute the multiplicative order of n modulo r
unsigned long find_order(mpz_t n, unsigned long r)
{
    mpz_t mod_result, r_mpz;
    mpz_init(mod_result);
    mpz_init_set_ui(r_mpz, r);

    for (unsigned long k = 1; k <= r; k++)
    {
        mpz_powm_ui(mod_result, n, k, r_mpz);
        if (mpz_cmp_ui(mod_result, 1) == 0)
        {
            mpz_clear(mod_result);
            mpz_clear(r_mpz);
            return k;
        }
    }

    mpz_clear(mod_result);
    mpz_clear(r_mpz);
    return r + 1; // Not found
}

// Function to check if a number is a perfect power
int is_perfect_power(mpz_t n)
{
    if (mpz_cmp_ui(n, 1) == 0)
        return 1;

    // Get the bit length of n
    size_t bit_length = mpz_sizeinbase(n, 2);

    mpz_t root, result;
    mpz_init(root);
    mpz_init(result);

    // Check for b-th powers where 2 <= b <= log_2(n)
    for (unsigned long b = 2; b <= bit_length; b++)
    {
        // Compute the b-th root of n
        mpz_root(root, n, b);

        // Check if root^b = n
        mpz_pow_ui(result, root, b);
        if (mpz_cmp(result, n) == 0)
        {
            mpz_clear(root);
            mpz_clear(result);
            return 1;
        }
    }

    mpz_clear(root);
    mpz_clear(result);
    return 0;
}

// Function to check if a and b are coprime (gcd(a,b) = 1)
int is_coprime(unsigned long a, unsigned long b)
{
    unsigned long temp;
    while (b != 0)
    {
        temp = b;
        b = a % b;
        a = temp;
    }
    return (a == 1);
}

// Function to check if n passes the polynomial congruence test for primality
int polynomial_congruence_test(mpz_t n, unsigned long r)
{
    mpz_t coefficient, term, poly_eval, x_pow;
    mpz_init(coefficient);
    mpz_init(term);
    mpz_init(poly_eval);
    mpz_init(x_pow);

    // We need to check if (X+a)^n ≡ X^n + a (mod X^r - 1, n) for a from 1 to sqrt(r)*log(n)

    // Get the bit length of n
    size_t log_n = mpz_sizeinbase(n, 2);

    // Determine the upper bound for a
    unsigned long a_bound = (unsigned long)(sqrt(r) * log_n);
    if (a_bound < 1)
        a_bound = 1;

    for (unsigned long a = 1; a <= a_bound; a++)
    {
        // Initialize polynomial evaluation to 0
        mpz_set_ui(poly_eval, 0);

        // Compute (X+a)^n mod (X^r - 1, n)
        for (unsigned long i = 0; i <= r - 1; i++)
        {
            // Binomial coefficient (n choose i)
            mpz_bin_ui(coefficient, n, i);

            // Calculate a^(n-i) mod n
            mpz_t n_minus_i;
            mpz_init(n_minus_i);
            mpz_sub_ui(n_minus_i, n, i);

            mpz_t a_mpz;
            mpz_init_set_ui(a_mpz, a);
            mpz_powm(x_pow, a_mpz, n_minus_i, n);

            // Multiply coefficient and a^(n-i)
            mpz_mul(term, coefficient, x_pow);
            mpz_mod(term, term, n);

            // Add to polynomial evaluation
            mpz_add(poly_eval, poly_eval, term);
            mpz_mod(poly_eval, poly_eval, n);

            mpz_clear(n_minus_i);
            mpz_clear(a_mpz);
        }

        // Compare with X^n + a
        mpz_t expected;
        mpz_init(expected);
        mpz_set_ui(expected, a);

        if (mpz_cmp(poly_eval, expected) != 0)
        {
            mpz_clear(coefficient);
            mpz_clear(term);
            mpz_clear(poly_eval);
            mpz_clear(x_pow);
            mpz_clear(expected);
            return 0; // Not prime
        }

        mpz_clear(expected);
    }

    mpz_clear(coefficient);
    mpz_clear(term);
    mpz_clear(poly_eval);
    mpz_clear(x_pow);
    return 1; // Probably prime
}

// Main AKS primality test function
int aks_primality_test(mpz_t n)
{
    // Step 1: Check if n is a perfect power
    if (is_perfect_power(n))
    {
        return 0; // Not prime
    }

    // Step 2: Find the smallest r such that ord_r(n) > log_2(n)^2
    size_t log_n_squared = mpz_sizeinbase(n, 2);
    log_n_squared = log_n_squared * log_n_squared;

    unsigned long r = 2;
    while (r < mpz_get_ui(n))
    {
        if (is_coprime(r, mpz_get_ui(n)))
        {
            unsigned long ord = find_order(n, r);
            if (ord > log_n_squared)
            {
                break;
            }
        }
        r++;
    }

    // Step 3: Check if 1 < gcd(a,n) < n for some a ≤ r
    mpz_t gcd_result;
    mpz_init(gcd_result);

    for (unsigned long a = 2; a <= r; a++)
    {
        mpz_gcd_ui(gcd_result, n, a);
        if (mpz_cmp_ui(gcd_result, 1) > 0 && mpz_cmp(gcd_result, n) < 0)
        {
            mpz_clear(gcd_result);
            return 0; // Not prime
        }
    }
    mpz_clear(gcd_result);

    // Step 4: If n ≤ r, then n is prime
    if (mpz_cmp_ui(n, r) <= 0)
    {
        return 1; // Prime
    }

    // Step 5: Run the polynomial congruence test
    return polynomial_congruence_test(n, r);
}

// Main function for testing
int main(int argc, char *argv[])
{
    if (argc != 2)
    {
        printf("Usage: %s <number>\n", argv[0]);
        return 1;
    }

    mpz_t n;
    mpz_init_set_str(n, argv[1], 10);

    printf("Testing primality of: ");
    mpz_out_str(stdout, 10, n);
    printf("\n");

    // Start measuring time
    clock_t start_time = clock();

    int result = aks_primality_test(n);

    // Stop measuring time
    clock_t end_time = clock();
    double elapsed_time = ((double)(end_time - start_time)) / CLOCKS_PER_SEC;

    if (result)
    {
        printf("PRIME\n");
    }
    else
    {
        printf("COMPOSITE\n");
    }

    // Print execution time
    printf("Execution time: %.6f seconds\n", elapsed_time);

    mpz_clear(n);
    return 0;
}