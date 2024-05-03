#include "utils.hpp"

bool areDoublesEqual(double a, double b, double epsilon)
{
    return std::abs(a - b) < epsilon;
}

// 生成在范围 [l, r] 内的随机整数
int RandomNumberGenerator::generate(int l, int r)
{
    unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();
    // static std::random_device rd;                // 用于获取随机种子
    static std::mt19937 gen(seed);               // 随机数生成器
    std::uniform_int_distribution<> distr(l, r); // 定义随机数范围

    return distr(gen); // 生成并返回随机数
}

pair<int, int> findMinSumFactors(int k)
{
    for (int a = static_cast<int>(sqrt(k)); a >= 1; --a)
    {
        if (k % a == 0)
        {
            // b是k除以a的商
            int b = k / a;
            return {a, b};
        }
    }
    return {1, k}; // 若k为质数，返回1和k本身
}
