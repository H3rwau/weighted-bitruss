#ifndef __WEIGHTED_BIPARTITE_GRAPH_H__
#define __WEIGHTED_BIPARTITE_GRAPH_H__

#include "utils.hpp"
#include "union_find.hpp"
class BGraph
{
public:
    intV numU;
    intV numV;
    intV realnumU;
    intV realnumV;
    intV numT;
    intE numE;
    intB maxK;
    vector<vector<intV>> adj;
    vector<vector<intE>> eId;
    vector<intV> deg;
    vector<intV> uLabels;
    vector<intV> vLabels;
    vector<intV> deleted;
    DisjSetforEdge *butterflyUnion;
    unordered_map<Edge, double, EdgeHash> weightMap;
    unordered_map<Edge, intB, EdgeHash> bitrussMap;
    vector<intV> labelsToV;
    vector<pair<intV, intV>> eIdToV;
    std::vector<intE> butterflyCnt;
    std::vector<intE> bitrussVal;
    vector<vector<intE>> btMap;
    vector<double> wtMap;
    // after reordering,get id and edge by
    //    intV neigh = G.adj[v][i];
    //    intE e3 = G.eId[v][i];
    BGraph()
        : numU(0), numV(0), numE(0), numT(0)
    {
        butterflyUnion = nullptr;
    }
    BGraph(intV V, intV U) : numV(V), numU(U), numT(U + V), numE(0)
    {
        butterflyUnion = nullptr;
        adj.resize(numT);
        deleted.resize(numT, 0);
        uLabels.resize(numU, UINT_MAX);
        vLabels.resize(numV, UINT_MAX);
        deg.resize(numT, 0);
    }
    inline vector<intV> &get_neigh(intV v, intV &degV);
    void build_by_edge(vector<pair<Edge, pair<double, intB>>> &tempEdge);
    void build_by_edge2(vector<Edge> &tempEdge);

    void sort_adj(vector<intV> &priority);
    void sort_weight_descending(std::vector<intV> &sortedLabels);
    void sort_weight_new(std::vector<intV> &sortedLabels);
    void compute_deg();
    void init_btmap();
    void init_weightmap();
    void read_graph(std::string &filename);
    void read_graph_gen_weight(std::string &filename);
    void sort_adj();
    Edge eIdtoEdge(intE eid, vector<intV> &labelsToVertex);
    void sort_deg(std::vector<intV> &sortedLabels);
    void reorder_in_place(vector<intV> &newLabels);
    void k_bitruss_compute(intB k, vector<intE> &edgeV, BGraph &ktG, bool unionBF = false);
    void init_unionButterflty();
    void destroy_unionButterflty();
    void k_bitruss_new(vector<int> &isDeleted, intB k);
    ~BGraph()
    {
        for (intV i = 0; i < numT; i++)
            free_vec(adj[i]);
        free_vec(adj);
        free_vec(deg);
        free_vec(uLabels);
        free_vec(vLabels);
        free_vec(eId);
        free_vec(deleted);
    };
};

inline std::vector<intV> &BGraph::get_neigh(intV v, intV &degV)
{
    degV = deg[v];
    return adj[v];
}

#endif