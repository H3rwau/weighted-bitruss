#ifndef __UTILS_HPP__
#define __UTILS_HPP__

#include <iostream>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <string>
#include <cmath>
#include <climits>
#include <random>
#include <numeric>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <set>
#include <random>
#include <algorithm>
#include <map>
#include <stack>
#include <queue>
#include <memory>
#include <chrono>
#include <assert.h>

using namespace std;

typedef unsigned int intV;
typedef unsigned int intE;
typedef unsigned int intB;
typedef pair<intV, intV> Edge;

bool areDoublesEqual(double a, double b, double epsilon = 1e-6);

class RandomNumberGenerator
{
public:
    // 生成在范围 [l, r] 内的随机整数
    int generate(int l, int r);
};

template <typename T>
inline void hash_combine(std::size_t &seed, const T &val)
{
    seed ^= std::hash<T>()(val) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
}
// auxiliary generic functions to create a hash value using a seed
template <typename T>
inline void hash_val(std::size_t &seed, const T &val)
{
    hash_combine(seed, val);
}
template <typename T, typename... Types>
inline void hash_val(std::size_t &seed, const T &val, const Types &...args)
{
    hash_combine(seed, val);
    hash_val(seed, args...);
}

template <typename... Types>
inline std::size_t hash_val(const Types &...args)
{
    std::size_t seed = 0;
    hash_val(seed, args...);
    return seed;
}

struct EdgeHash
{
    template <class T1, class T2>
    std::size_t operator()(const std::pair<T1, T2> &p) const
    {
        return hash_val(p.first, p.second);
    }
};

struct EdgeComp
{
    template <class T1, class T2>
    bool operator()(const std::pair<T1, T2> &p1, const std::pair<T1, T2> &p2) const
    {
        if (p1.first == p2.first)
            return p1.second < p2.second;
        return p1.first < p2.first;
    }
};

struct ButterflyCntComp
{
    template <class T1, class T2>
    bool operator()(const std::pair<T1, T2> &p1, const std::pair<T1, T2> &p2) const
    {
        return p1.second < p2.second;
    }
};

struct WeightComp
{
    template <class T1>
    bool operator()(const std::pair<T1, double> &p1, const std::pair<T1, double> &p2) const
    {
        const double eps = 1e-6;
        return p1.second > p2.second + eps;
    }
};

template <typename T1, typename T2>
class valCompareGreater
{
    const vector<T2> &valueVec;

public:
    valCompareGreater(const vector<T2> &vVec) : valueVec(vVec) {}
    bool operator()(const T1 &i1, const T1 &i2) const
    {
        return valueVec[i1] > valueVec[i2];
    }
};

template <typename T1, typename T2>
class valCompareLesser
{
    const vector<T2> &valueVec;

public:
    valCompareLesser(const vector<T2> &vVec) : valueVec(vVec) {}
    bool operator()(const T1 &i1, const T1 &i2) const
    {
        return valueVec[i1] < valueVec[i2];
    }
};

template <typename T1, typename T2>
class valMapCompareGreater
{
    const map<T1, T2> &valueMap;

public:
    valMapCompareGreater(const map<T1, T2> &mapV) : valueMap(mapV) {}
    bool operator()(const T1 &i1, const T1 &i2) const
    {
        return valueMap[i1] > valueMap[i2];
    }
};

template <typename T1, typename T2>
class valMapCompareLesser
{
    const map<T1, T2> &valueMap;

public:
    valMapCompareLesser(const map<T1, T2> &mapV) : valueMap(mapV) {}
    bool operator()(const T1 &i1, const T1 &i2) const
    {
        return valueMap[i1] < valueMap[i2];
    }
};

template <typename T1, typename T2>
void sortKVmap(vector<T1> &keyVec, map<T1, T2> &valueMap) // sort keyVec based on valueVec, index 0 means it is biggest in valueVec
{
    stable_sort(keyVec.begin(), keyVec.end(), valCompareGreater<T1, T2>(valueMap));
}

template <typename T1, typename T2>
void sortKVmap_Increasing(vector<T1> &keyVec, map<T1, T2> &valueMap) // sort keyVec based on valueVec, index 0 means it is smallest in valueVec
{
    stable_sort(keyVec.begin(), keyVec.end(), valCompareLesser<T1, T2>(valueMap));
}

template <typename T1, typename T2>
void sortKV(vector<T1> &keyVec, vector<T2> &valueVec) // sort keyVec based on valueVec, index 0 means it is biggest in valueVec
{
    stable_sort(keyVec.begin(), keyVec.end(), valCompareGreater<T1, T2>(valueVec));
}

template <typename T1, typename T2>
void sortKV_Increasing(vector<T1> &keyVec, vector<T2> &valueVec) // sort keyVec based on valueVec, index 0 means it is smallest in valueVec
{
    stable_sort(keyVec.begin(), keyVec.end(), valCompareLesser<T1, T2>(valueVec));
}

template <typename T1, class compare>
void sortIndices(vector<T1> &idxVec, compare comp)
{
    stable_sort(idxVec.begin(), idxVec.end(), comp);
}

template <typename Tout, typename Tin>
Tout vecAccuSum(vector<Tin> &inv)
{
    Tout res = 0;
    size_t vSize = inv.size();
    for (size_t i = 0; i < vSize; i++)
        res += inv[i];
    return res;
}

template <typename T>
void invertMap(vector<T> &iMap, vector<T> &oMap)
{
    oMap.resize(iMap.size());
    for (size_t i = 0; i < iMap.size(); i++)
        oMap[iMap[i]] = i;
}

template <typename T>
void free_vec(vector<T> &vec)
{
    vector<T> dv;
    vec.swap(dv);
}

template <typename T>
void initVec(vector<T> &vec, T val)
{
    size_t numE = vec.size();
    for (size_t i = 0; i < numE; i++)
        vec[i] = val;
}
template <typename T>
void printVec(vector<T> &vec)
{
    for (auto &t : vec)
        cout << t << " ";
    cout << endl;
}
template <typename T>
void print2DVec(vector<vector<T>> &vec)
{
    for (auto &vv : vec)
    {
        for (auto &t : vv)
            cout << t << " ";
        cout << endl;
    }
}
template <typename T1, typename T2>
void printVecforPair(vector<pair<T1, T2>> &vec)
{
    for (auto &t : vec)
        cout << "(" << t.first << ", " << t.second << ") ";
    cout << endl;
}

template <typename T1, typename T2>
void printVecforindex(vector<vector<T1>> &vec, T2 index)
{
    cout << index << " : ";
    for (auto &t : vec[index])
        cout << t << " ";
    cout << endl;
}

template <typename T1, typename T2>
void printbutterflyforedge(vector<vector<pair<T1, T1>>> &vec, unordered_map<pair<T1, T1>, T2, EdgeHash> bmp, pair<T1, T1> edge)
{
    cout << edge.first << "," << edge.second << " : ";
    int i = 1;
    for (auto &v : vec)
    {
        cout << i++ << "-> ";
        for (auto &e : v)
        {
            cout << "(" << e.first << "," << e.second << "): " << bmp[e]
                 << " ";
        }
        cout << endl;
    }
}

template <typename T1, typename T2>
void printMapforPair(map<pair<T1, T1>, T2> &m)
{
    for (auto &ep : m)
    {
        cout << "(" << ep.first.first << ", " << ep.first.second << ")  bitruss: " << m[ep.first] << endl;
    }
    cout << endl;
}

template <typename T>
T minVec(vector<T> &vec)
{
    auto res = INT64_MAX;
    for (auto &t : vec)
    {
        if (t < res)
            res = t;
    }
    return res;
}
template <typename T>
T maxVec(vector<T> &vec)
{
    auto res = INT64_MIN;
    for (auto &t : vec)
    {
        if (t > res)
            res = t;
    }
    return res;
}

pair<int, int> findMinSumFactors(int k);

#endif