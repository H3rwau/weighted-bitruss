#ifndef __DECOMPOSE_HPP__
#define __DECOMPOSE_HPP__
#include "weighted_bipartite_graph.hpp"
void label_edges(BGraph &G);

void edgeId_to_vertices(BGraph &G, std::vector<std::pair<intV, intV>> &eIdToV);
void decompose(BGraph &G);
bool kb_decompose(BGraph &G, intB k);
void count_per_edge(BGraph &G, std::vector<intE> &opCnt, std::vector<intV> &wedgeCnt);
void count_per_edge2(BGraph &G, std::vector<intE> &opCnt, std::vector<intV> &wedgeCnt);
void count_per_edge3(BGraph &G, std::vector<intE> &opCnt, std::vector<intV> &wedgeCnt, vector<int> &isDeleted);
void union_BF(BGraph &G, vector<int> &inQueue, std::vector<intV> &wedgeCnt);
#endif