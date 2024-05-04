#ifndef __WEIGHTED_COMMUNITY_HPP__
#define __WEIGHTED_COMMUNITY_HPP__
#include "weighted_bipartite_graph.hpp"

void shrink(BGraph &G);
void shrink_unionbf(BGraph &G);
void top_r_bitruss_weighted3(BGraph &G, intB k, intV r);
void top_r_bitruss_weighted2(BGraph &G, intB k, intV r);
intE findstartEdge(intE &smallest_index, vector<intE> &edgeV, vector<int> &inQueue);
void get_cur_community(BGraph &ktG, vector<bool> &isProcessed, vector<Edge> &cur_community);
void get_cur_community_butterfly_connected(const BGraph &ktG, const vector<int> &isProcessed, const vector<intE> &hop2Size, intE ce, vector<Edge> &cur_community, vector<intE> &need_deleted);
void get_cur_community_butterfly_connected2(BGraph &ktG, vector<int> &isProcessed, intE ce, vector<Edge> &cur_community, vector<intE> &need_deleted);

void top_r_bitruss_weighted_local(BGraph &G, intB k, intV r);
void top_r_bitruss_weighted_local2(BGraph &G, intB k, intV r);
intE compute_init_weight(BGraph &ktG, vector<intE> &edgeV, intB k);
intE compute_next_weight(BGraph &ktG, vector<intE> &edgeV, intE firstEdgeid);
bool kbitruss_verify(BGraph &ktG, vector<intE> &edgeV, intB k, intE mid);

void construct(BGraph &oG, vector<intE> &edgeV, int l, intB k, double threshold, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, vector<pair<double, vector<Edge>>> &res, intV r);
void construct2(BGraph &oG, vector<intE> &edgeV, vector<int> &isDeleted, int l, intB k, double threshold, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, vector<pair<double, vector<Edge>>> &res, intV r);
void computeKeyEdge(intB k, BGraph &Gres, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, double threshold);
void computeKeyEdge2(intB k, BGraph &Gres, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, double threshold, vector<int> &inQueue,intE numEdgebitruss);
void enumerateCommunities(BGraph &ktG, vector<intE> &edgeV, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, vector<pair<double, vector<Edge>>> &res, intV r);
void union_find_bfcc(BGraph &Gres, vector<intE> &edgeV, intE smallest_index, vector<int> &inQueue, vector<intE> &deletedEdgeV);
#endif