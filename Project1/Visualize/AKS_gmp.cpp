#include <iostream>
#include <vector>
#include <cmath>
#include <gmpxx.h>

class AKSPrimalityTest
{
private:
    // Multiply two polynomials modulo n
    static std::vector<mpz_class> multiplyPoly(
        const std::vector<mpz_class> &poly1,
        const std::vector<mpz_class> &poly2,
        const mpz_class &mod)
    {
        std::vector<mpz_class> result(poly1.size() + poly2.size() - 1, 0);

        for (size_t i = 0; i < poly1.size(); i++)
        {
            for (size_t j = 0; j < poly2.size(); j++)
            {
                result[i + j] += (poly1[i] * poly2[j]) % mod;
                result[i + j] %= mod;
            }
        }

        return result;
    }

    // Reduce polynomial modulo x^r - 1
    static std::vector<mpz_class> reducePolyModXrMinus1(
        const std::vector<mpz_class> &poly,
        const mpz_class &r,
        const mpz_class &mod)
    {
        std::vector<mpz_class> result(r.get_ui(), 0);

        for (size_t i = 0; i < poly.size(); i++)
        {
            result[i % r.get_ui()] += poly[i];
            result[i % r.get_ui()] %= mod;
        }

        return result;
    }

    // Expand polynomial using modular exponentiation
    static std::vector<mpz_class> expandPolyMod(
        const mpz_class &a,
        const mpz_class &n,
        const mpz_class &mod)
    {
        std::vector<mpz_class> result = {1};
        std::vector<mpz_class> poly = {a, 1};

        // Convert n to binary
        std::string bin_n;
        mpz_class temp = n;
        while (temp > 0)
        {
            bin_n = (temp % 2 == 1 ? '1' : '0') + bin_n;
            temp /= 2;
        }

        for (char bit : bin_n)
        {
            result = multiplyPoly(result, result, mod);

            if (bit == '1')
            {
                result = multiplyPoly(result, poly, mod);
            }
        }

        return result;
    }

    // Check if number is a perfect power
    static bool isPerfectPower(const mpz_class &n)
    {
        mpz_class maxLog = mpz_class(log2(n.get_d())) + 1;

        for (mpz_class b = 2; b <= maxLog; b++)
        {
            mpz_class low = 1, high = n;

            while (low <= high)
            {
                mpz_class mid = (low + high) / 2;
                mpz_class power = 1;
                bool overflow = false;

                for (int i = 0; i < b.get_ui(); i++)
                {
                    if (power > n / mid)
                    {
                        overflow = true;
                        break;
                    }
                    power *= mid;
                }

                if (overflow || power > n)
                    high = mid - 1;
                else if (power < n)
                    low = mid + 1;
                else
                    return true;
            }
        }

        return false;
    }

public:
    // Main AKS primality test
    static bool aksPrimalityTest(const mpz_class &n)
    {
        // Basic checks
        if (n <= 1)
            return false;
        if (n == 2 || n == 3)
            return true;
        if (n % 2 == 0)
            return false;

        // Check if perfect power
        if (isPerfectPower(n))
            return false;

        // Compute log(n)^2
        mpz_class logSquared = mpz_class(pow(log2(n.get_d()), 2));
        mpz_class r = 2;

        // Find suitable r
        while (r <= std::max(mpz_class(3), logSquared))
        {
            // Check GCD
            mpz_class gcd_nr;
            mpz_gcd(gcd_nr.get_mpz_t(), n.get_mpz_t(), r.get_mpz_t());

            if (gcd_nr > 1)
            {
                if (n > r)
                    return false;
                return n == r;
            }

            // Compute order
            mpz_class ord_r = 1;
            mpz_class power = n % r;

            while (power != 1 && ord_r <= logSquared)
            {
                power = (power * n) % r;
                ord_r++;
            }

            if (ord_r > logSquared)
                break;

            r++;
        }

        // Additional checks
        for (mpz_class a = 2; a <= r; a++)
        {
            mpz_class gcd_an;
            mpz_gcd(gcd_an.get_mpz_t(), a.get_mpz_t(), n.get_mpz_t());

            if (gcd_an > 1)
                return a == n;
        }

        if (n <= r)
            return true;

        // Compute limit for final check
        mpz_class limit = mpz_class(sqrt(r.get_d() - 1) * log(n.get_d()));

        // Final polynomial comparison
        for (mpz_class a = 1; a <= limit; a++)
        {
            std::vector<mpz_class> leftPoly = expandPolyMod(a, n, n);
            leftPoly = reducePolyModXrMinus1(leftPoly, r, n);

            std::vector<mpz_class> rightPoly(r.get_ui(), 0);
            rightPoly[0] = a;
            rightPoly[n % r.get_ui()] = (rightPoly[n % r.get_ui()] + 1) % n;

            if (leftPoly != rightPoly)
                return false;
        }

        return true;
    }
};

int main()
{
    // Test some prime and composite numbers
    std::vector<mpz_class> testNumbers = {
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
        // Large prime numbers
        "1000000007", // 32-bit prime
        "1000000009", // 32-bit prime
        "1000000021", // 32-bit prime
        // Larger numbers for testing
        "18446744073709551557", // 64-bit prime
        "18446744073709551619"  // Another 64-bit prime
    };

    std::vector<mpz_class> composites = {
        4, 6, 8, 9, 10, 12, 14, 15, 16, 18, 20,
        // Larger composite numbers
        "1000000008",          // Composite
        "18446744073709551616" // Composite 2^64
    };

    std::cout << "Testing Primes:\n";
    for (const auto &n : testNumbers)
    {
        bool result = AKSPrimalityTest::aksPrimalityTest(n);
        std::cout << n << " is prime: " << (result ? "true" : "false") << std::endl;
    }

    std::cout << "\nTesting Composites:\n";
    for (const auto &n : composites)
    {
        bool result = AKSPrimalityTest::aksPrimalityTest(n);
        std::cout << n << " is prime: " << (result ? "true" : "false") << std::endl;
    }

    return 0;
}