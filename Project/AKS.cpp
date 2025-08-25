#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <bitset>
#include <string>
#include <chrono>
using namespace std;

vector<long long> multiplyPoly(const vector<long long> &poly1, const vector<long long> &poly2, long long mod)
{
    vector<long long> result(poly1.size() + poly2.size() - 1, 0);

    for (size_t i = 0; i < poly1.size(); i++)
    {
        for (size_t j = 0; j < poly2.size(); j++)
        {
            result[i + j] = (result[i + j] + (poly1[i] * poly2[j]) % mod) % mod;
        }
    }

    return result;
}

vector<long long> reducePolyModXrMinus1(const vector<long long> &poly, long long r, long long mod)
{
    vector<long long> result(r, 0);

    for (size_t i = 0; i < poly.size(); i++)
    {
        result[i % r] = (result[i % r] + poly[i]) % mod;
    }

    return result;
}

vector<long long> expandPolyMod(long long a, long long n, long long mod)
{
    vector<long long> result = {1};

    string bin_n;
    long long temp = n;
    while (temp > 0)
    {
        bin_n = (temp % 2 ? '1' : '0') + bin_n;
        temp /= 2;
    }

    vector<long long> poly = {a, 1};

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

bool isPerfectPower(long long n)
{
    long long maxLog = static_cast<long long>(log2(n)) + 1;

    for (long long b = 2; b <= maxLog; b++)
    {
        long long low = 1, high = n;

        while (low <= high)
        {
            long long mid = low + (high - low) / 2;
            long long power = 1;
            bool overflow = false;

            for (int i = 0; i < b; i++)
            {
                if (power > n / mid)
                {
                    overflow = true;
                    break;
                }
                power *= mid;
            }

            if (overflow || power > n)
            {
                high = mid - 1;
            }
            else if (power < n)
            {
                low = mid + 1;
            }
            else
            {
                return true;
            }
        }
    }

    return false;
}

bool aksPrimalityTest(long long n)
{
    if (n <= 1)
        return false;
    if (n == 2 || n == 3)
        return true;
    if (n % 2 == 0)
        return false;

    if (isPerfectPower(n))
    {
        return false;
    }

    double logSquared = pow(log2(n), 2);
    long long r = 2;

    while (r <= max(3LL, static_cast<long long>(logSquared)))
    {
        long long gcd_nr = gcd(n, r);
        if (gcd_nr > 1)
        {
            if (n > r)
            {
                return false;
            }
            return n == r;
        }

        long long ord_r = 1;
        long long power = n % r;

        while (power != 1 && ord_r <= logSquared)
        {
            power = (power * n) % r;
            ord_r++;
        }

        if (ord_r > logSquared)
        {
            break;
        }

        r++;
    }

    for (long long a = 2; a <= r; a++)
    {
        long long gcd_an = gcd(a, n);
        if (gcd_an > 1)
        {
            return a == n;
        }
    }

    if (n <= r)
    {
        return true;
    }

    long long limit = static_cast<long long>(sqrt(r - 1) * log(n));

    for (long long a = 1; a <= limit; a++)
    {
        vector<long long> leftPoly = expandPolyMod(a, n, n);
        leftPoly = reducePolyModXrMinus1(leftPoly, r, n);

        vector<long long> rightPoly(r, 0);
        rightPoly[0] = a;
        rightPoly[n % r] = (rightPoly[n % r] + 1) % n;

        if (leftPoly != rightPoly)
        {
            return false;
        }
    }

    return true;
}

// int main()
// {
//     // vector<long long> testNumbers = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};

//     // Largest 32 bit prime number = 2147483647
//     vector<long long> testNumbers = {2147483647};

//     cout << "Testing AKS primality test:" << endl;
//     for (long long n : testNumbers)
//     {
//         auto start_time = std::chrono::high_resolution_clock::now(); // Start timing

//         bool result = aksPrimalityTest(n);

//         auto end_time = std::chrono::high_resolution_clock::now(); // End timing
//         double elapsed_time = std::chrono::duration<double>(end_time - start_time).count();

//         cout << n << " is prime: " << (result ? "true" : "false")
//              << " (Time: " << elapsed_time << " sec)" << endl;
//     }

//     // cout << "\nTesting some composites:" << endl;
//     // vector<long long> composites = {4, 6, 8, 9, 10, 12, 14, 15, 16, 18, 20};
//     // for (long long n : composites)
//     // {
//     //     auto start_time = std::chrono::high_resolution_clock::now(); // Start timing

//     //     bool result = aksPrimalityTest(n);

//     //     auto end_time = std::chrono::high_resolution_clock::now(); // End timing
//     //     double elapsed_time = std::chrono::duration<double>(end_time - start_time).count();

//     //     cout << n << " is prime: " << (result ? "true" : "false")
//     //          << " (Time: " << elapsed_time << " sec)" << endl;
//     // }

//     return 0;
// }