#ifndef __UNION_FIND_HPP__
#define __UNION_FIND_HPP__
#include "utils.hpp"

class DisjSet
{
private:
    std::vector<intV> parent;
    std::vector<intV> rank; // 秩

public:
    DisjSet(int max_size) : parent(std::vector<intV>(max_size)),
                            rank(std::vector<intV>(max_size, 0))
    {
        for (int i = 0; i < max_size; ++i)
            parent[i] = i;
    }
    int find(int x)
    {
        return x == parent[x] ? x : (parent[x] = find(parent[x]));
    }
    void to_union(int x1, int x2)
    {
        int f1 = find(x1);
        int f2 = find(x2);
        if (rank[f1] > rank[f2])
            parent[f2] = f1;
        else
        {
            parent[f1] = f2;
            if (rank[f1] == rank[f2])
                ++rank[f2];
        }
    }
    bool is_same(int e1, int e2)
    {
        return find(e1) == find(e2);
    }
    int num_connected(unordered_set<intV> &vertexV)
    {
        int cnt = 0;
        for (auto &id : vertexV)
        {
            if (find(id) == id)
                cnt++;
        }
        return cnt;
    }
};

class DisjSetforEdge
{
public:
    std::vector<intE> parent;
    std::vector<intE> rank; // 秩

    DisjSetforEdge(int max_size) : parent(std::vector<intE>(max_size)),
                                   rank(std::vector<intE>(max_size, 0))
    {
        for (int i = 0; i < max_size; ++i)
            parent[i] = i;
    }
    intE find(intE x)
    {
        return x == parent[x] ? x : (parent[x] = find(parent[x]));
    }
    void to_union(intE x1, intE x2)
    {
        intE f1 = find(x1);
        intE f2 = find(x2);
        if (rank[f1] > rank[f2])
            parent[f2] = f1;
        else
        {
            parent[f1] = f2;
            if (rank[f1] == rank[f2])
                ++rank[f2];
        }
    }
    bool is_same(intE e1, intE e2)
    {
        return find(e1) == find(e2);
    }
    int num_connected(unordered_set<intE> &vertexV)
    {
        int cnt = 0;
        for (auto &id : vertexV)
        {
            if (find(id) == id)
                cnt++;
        }
        return cnt;
    }
};

#endif