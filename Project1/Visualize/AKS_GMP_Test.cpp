#include <iostream>
#include <vector>
#include <cmath>
#include <chrono>
#include <gmpxx.h>

class AKSPrimalityTest
{
private:
    // Previous implementation methods (multiplyPoly, reducePolyModXrMinus1, etc.) remain the same as in previous artifact

public:
    // Main AKS primality test (same as previous implementation)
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

    // Miller-Rabin primality test for faster preliminary checking
    static bool millerRabinTest(const mpz_class &n, int k = 5)
    {
        if (n <= 1 || n == 4)
            return false;
        if (n <= 3)
            return true;

        // Write n as 2^r * d + 1
        mpz_class d = n - 1;
        int r = 0;
        while (d % 2 == 0)
        {
            d /= 2;
            r++;
        }

        // Witness loop
        for (int i = 0; i < k; i++)
        {
            mpz_class a;
            gmp_randclass rand(gmp_randinit_default);
            rand.seed(time(NULL) + i);
            a = rand.get_z_range(n - 4) + 2;

            mpz_class x;
            mpz_powm(x.get_mpz_t(), a.get_mpz_t(), d.get_mpz_t(), n.get_mpz_t());

            if (x == 1 || x == n - 1)
                continue;

            bool probably_composite = true;
            for (int j = 0; j < r - 1; j++)
            {
                mpz_powm_ui(x.get_mpz_t(), x.get_mpz_t(), 2, n.get_mpz_t());
                if (x == n - 1)
                {
                    probably_composite = false;
                    break;
                }
            }

            if (probably_composite)
                return false;
        }
        return true;
    }
};

// Time complexity analysis function
void analyzeTimeComplexity(const mpz_class &n)
{
    auto start = std::chrono::high_resolution_clock::now();
    bool result = AKSPrimalityTest::aksPrimalityTest(n);
    auto end = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double, std::milli> duration = end - start;

    std::cout << "Number: " << n << std::endl;
    std::cout << "Is Prime: " << (result ? "true" : "false") << std::endl;
    std::cout << "Time taken: " << duration.count() << " ms" << std::endl;

    // Rough time complexity estimation
    double log_n = log2(n.get_d());
    std::cout << "Estimated Complexity: O(log^6(n)) ≈ "
              << pow(log_n, 6) << " operations" << std::endl;
}

int main()
{
    // Preliminary small number tests
    std::vector<mpz_class> smallPrimes = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29};
    std::vector<mpz_class> smallComposites = {4, 6, 8, 9, 10, 12, 14, 15, 16, 18, 20};

    std::cout << "Small Primes Test:\n";
    for (const auto &prime : smallPrimes)
    {
        bool aksResult = AKSPrimalityTest::aksPrimalityTest(prime);
        bool millerRabinResult = AKSPrimalityTest::millerRabinTest(prime);
        std::cout << prime << ": AKS=" << aksResult << ", Miller-Rabin=" << millerRabinResult << std::endl;
    }

    std::cout << "\nSmall Composites Test:\n";
    for (const auto &composite : smallComposites)
    {
        bool aksResult = AKSPrimalityTest::aksPrimalityTest(composite);
        bool millerRabinResult = AKSPrimalityTest::millerRabinTest(composite);
        std::cout << composite << ": AKS=" << aksResult << ", Miller-Rabin=" << millerRabinResult << std::endl;
    }

    // Generate and test larger numbers
    gmp_randclass rand(gmp_randinit_default);
    rand.seed(time(NULL));

    // 64-bit numbers
    std::cout << "\n64-bit Number Tests:\n";
    mpz_class largePrime64 = rand.get_z_bits(63) | (1ULL << 62);
    mpz_class largeComposite64 = largePrime64 * (largePrime64 + 1);

    std::cout << "64-bit Prime Candidate:\n";
    analyzeTimeComplexity(largePrime64);

    std::cout << "\n64-bit Composite Candidate:\n";
    analyzeTimeComplexity(largeComposite64);

    // 128-bit numbers
    std::cout << "\n128-bit Number Tests:\n";
    mpz_class largePrime128 = rand.get_z_bits(127) | (1ULL << 126);
    mpz_class largeComposite128 = largePrime128 * (largePrime128 + 1);

    std::cout << "128-bit Prime Candidate:\n";
    analyzeTimeComplexity(largePrime128);

    std::cout << "\n128-bit Composite Candidate:\n";
    analyzeTimeComplexity(largeComposite128);

    return 0;
}