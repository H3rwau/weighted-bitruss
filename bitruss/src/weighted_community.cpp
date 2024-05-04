#include "weighted_community.hpp"
#include "decompose.hpp"
#include "union_find.hpp"
#include "global.hpp"
#include "time.hpp"
#include "kheap.hpp"

intE findstartEdge(intE &smallest_index, vector<intE> &edgeV, vector<int> &inQueue)
{
    for (int i = smallest_index; i < edgeV.size(); i++)
    {
        if (inQueue[edgeV[i]] != 2)
        {
            smallest_index = i;
            return edgeV[i];
        }
    }
    return -1;
}

void shrink(BGraph &G)
{
    vector<intV> &labelsToVertex(G.labelsToV);
    G.sort_deg(labelsToVertex);
    vector<intV> vertexToLabels;
    invertMap(labelsToVertex, vertexToLabels);
    // printVec(vertexToLabels);
    G.reorder_in_place(vertexToLabels);
    // printVec(vertexToLabels);

    label_edges(G);

    std::vector<intE> &butterflyCnt(G.butterflyCnt);
    vector<intV> wedgeCnt(G.numT, 0);
    count_per_edge(G, butterflyCnt, wedgeCnt);
    // intB totCnt = vecAccuSum<intB, intE>(butterflyCnt) / 4;

    std::vector<intE> &tipVal(G.bitrussVal);
    tipVal = butterflyCnt;

    // edge ID to vertices (u,v)
    std::vector<std::pair<intV, intV>> &eIdToV(G.eIdToV);
    edgeId_to_vertices(G, eIdToV);

    G.adj.resize(G.realnumU + G.realnumV);
    G.eId.resize(G.realnumU + G.realnumV);
    G.deg.resize(G.realnumU + G.realnumV);
    G.labelsToV.resize(G.realnumU + G.realnumV);
    G.deleted.resize(G.realnumU + G.realnumV);
    G.uLabels.resize(G.realnumU);
    G.vLabels.resize(G.realnumV);
    G.bitrussVal.resize(eIdToV.size());
    G.wtMap.resize(eIdToV.size());
    // update btMap and wtMap

    G.numT = G.realnumU + G.realnumV;
    for (intE eid = 0; eid < G.wtMap.size(); eid++)
    {
        Edge e = eIdToV[eid];
        intV origin_u = G.labelsToV[e.first];
        intV origin_v = G.labelsToV[e.second];
        if (origin_v < origin_u)
            swap(origin_u, origin_v);
        G.wtMap[eid] = G.weightMap[{origin_u, origin_v}];
        G.bitrussVal[eid] = G.bitrussMap[{origin_u, origin_v}];
    }
}

void shrink_unionbf(BGraph &G)
{
    // cout << "shink_unionbf start" << endl;
    vector<intV> &labelsToVertex(G.labelsToV);
    G.sort_deg(labelsToVertex);
    vector<intV> vertexToLabels;
    invertMap(labelsToVertex, vertexToLabels);
    // printVec(vertexToLabels);
    G.reorder_in_place(vertexToLabels);
    // printVec(vertexToLabels);

    label_edges(G);

    std::vector<intE> &butterflyCnt(G.butterflyCnt);
    vector<intV> wedgeCnt(G.numT, 0);
    // cout << "count butterfly and unionBF" << endl;
    count_per_edge2(G, butterflyCnt, wedgeCnt);
    // intB totCnt = vecAccuSum<intB, intE>(butterflyCnt) / 4;

    // cout << "unionBF over" << endl;
    std::vector<intE> &tipVal(G.bitrussVal);
    tipVal = butterflyCnt;

    // edge ID to vertices (u,v)
    std::vector<std::pair<intV, intV>> &eIdToV(G.eIdToV);
    edgeId_to_vertices(G, eIdToV);

    G.adj.resize(G.realnumU + G.realnumV);
    G.eId.resize(G.realnumU + G.realnumV);
    G.deg.resize(G.realnumU + G.realnumV);
    G.labelsToV.resize(G.realnumU + G.realnumV);
    G.deleted.resize(G.realnumU + G.realnumV);
    G.uLabels.resize(G.realnumU);
    G.vLabels.resize(G.realnumV);
    G.bitrussVal.resize(eIdToV.size());
    G.wtMap.resize(eIdToV.size());
    // update btMap and wtMap

    G.numT = G.realnumU + G.realnumV;
    for (intE eid = 0; eid < G.wtMap.size(); eid++)
    {
        Edge e = eIdToV[eid];
        intV origin_u = G.labelsToV[e.first];
        intV origin_v = G.labelsToV[e.second];
        if (origin_v < origin_u)
            swap(origin_u, origin_v);
        G.wtMap[eid] = G.weightMap[{origin_u, origin_v}];
        G.bitrussVal[eid] = G.bitrussMap[{origin_u, origin_v}];
    }
    // cout << "shink_unionbf over" << endl;
}

void get_cur_community(BGraph &ktG, vector<bool> &isProcessed, vector<Edge> &cur_community)
{
    for (auto i = 0; i < ktG.eIdToV.size(); i++)
    {
        if (isProcessed[i])
            continue;
        Edge e = ktG.eIdToV[i];
        e.first = ktG.labelsToV[e.first];
        e.second = ktG.labelsToV[e.second] - ktG.numU;
        cur_community.emplace_back(e);
    }
}
void get_cur_community_butterfly_connected(const BGraph &ktG, const vector<int> &isProcessed, const vector<intE> &hop2Size, intE ce, vector<Edge> &cur_community, vector<intE> &need_deleted)
{
    double findbcc_start = getWallTime();
    vector<bool> visited(ktG.numE, false);
    vector<intV> hop2Neighs(max(ktG.realnumU, ktG.realnumV));
    vector<intE> marked(ktG.numT, ktG.numE + 1);
    vector<intV> numW;
    double w = ktG.wtMap[ce]; // find all edge with weight == we
    numW.resize(ktG.numT);
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;
    intV hop2NeighsPtr = 0;
    queue<intE> mq;
    intE oe;
    mq.push(ce);
    visited[ce] = true; // visited == true means the edge is already in queue...
    while (!mq.empty())
    {
        oe = mq.front();
        mq.pop();

        // store the oe into the community res
        Edge cure = ktG.eIdToV[oe];
        if (areDoublesEqual(ktG.wtMap[oe], w))
            need_deleted.emplace_back(oe);
        cure.first = ktG.labelsToV[cure.first];
        cure.second = ktG.labelsToV[cure.second] - ktG.numU;
        cur_community.emplace_back(cure);

        // find butterfly
        intV u = ktG.eIdToV[oe].first;
        intV v = ktG.eIdToV[oe].second;
        if (hop2Size[u] > hop2Size[v])
            std::swap(u, v);

        // Mark neighbors of v
        for (intV i = 0; i < ktG.deg[v]; i++)
        {
            intV neigh = ktG.adj[v][i];
            intE e3 = ktG.eId[v][i];
            if ((neigh == u) || (isProcessed[e3] == 2))
                continue;
            marked[neigh] = e3;
        }

        // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
        for (intV i = 0; i < ktG.deg[u]; i++)
        {
            intV neigh = ktG.adj[u][i];
            intE e1 = ktG.eId[u][i];
            if ((neigh == v) || (isProcessed[e1] == 2))
                continue;
            bool butterfly_exists = false;
            // intV neighDeg;
            for (intV j = 0; j < ktG.deg[neigh]; j++)
            {
                intV neighOfNeigh = ktG.adj[neigh][j];
                intV e2 = ktG.eId[neigh][j];
                if ((isProcessed[e2] == 2) || (marked[neighOfNeigh] > ktG.numE)) // marked content <= ktG.numE means that the butterfly exists
                    continue;
                if (numW[neighOfNeigh] == 0)
                    hop2Neighs[hop2NeighsPtr++] = neighOfNeigh;
                numW[neighOfNeigh]++;

                if (visited[e2] != true)
                {
                    mq.push(e2);
                    visited[e2] = 1;
                }
                butterfly_exists = true;
            }
            if (butterfly_exists && visited[e1] != true)
            {
                mq.push(e1);
                visited[e1] = 1;
            }
        }

        for (intV i = 0; i < hop2NeighsPtr; i++)
        {
            intE e3 = marked[hop2Neighs[i]];
            // assert(e3 < ktG.numE);
            numW[hop2Neighs[i]] = 0;
            if (visited[e3] == true)
                continue;
            mq.push(e3);
            visited[e3] = 1;
        }
        // Reset 2-hop neighborhood
        hop2NeighsPtr = 0;

        // Reset marked neighbors of v
        for (intV i = 0; i < ktG.deg[v]; i++)
            marked[ktG.adj[v][i]] = ktG.numE + 1;
    }
    double findbcc_end = getWallTime();
    findbcc_time += findbcc_end - findbcc_start;
}

void get_cur_community_butterfly_connected2(BGraph &ktG, vector<int> &isProcessed, intE ce, vector<Edge> &cur_community, vector<intE> &need_deleted)
{
    vector<intV> numW;
    double w = ktG.wtMap[ce]; // find all edge with weight == we
    numW.resize(ktG.numT);
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;
    union_BF(ktG, isProcessed, numW);
    intE setID = ktG.butterflyUnion->find(ce);
    vector<intE> &pa = ktG.butterflyUnion->parent;
    for (int i = 0; i < pa.size(); i++)
    {
        if (ktG.butterflyUnion->find(i) == setID)
        {
            Edge cure = ktG.eIdToV[i];
            if (areDoublesEqual(ktG.wtMap[i], w))
                need_deleted.emplace_back(i);
            cure.first = ktG.labelsToV[cure.first];
            cure.second = ktG.labelsToV[cure.second] - ktG.numU;
            cur_community.emplace_back(cure);
        }
    }
    ktG.destroy_unionButterflty();
}

void top_r_bitruss_weighted3(BGraph &oG, intB k, intV r)
{
    vector<intE> edgeV;
    BGraph ktG;
    for (int i = k; i < oG.btMap.size(); i++)
    {
        edgeV.insert(edgeV.end(), oG.btMap[i].begin(), oG.btMap[i].end());
    }
    cout << "start computing maximal k-bitruss" << endl;
    oG.k_bitruss_compute(k, edgeV, ktG);
    cout << "end computing maximal k-bitruss" << endl;
    // sort edge in edgeV  according to weight
    edgeV.clear();
    edgeV.resize(ktG.eIdToV.size());
    iota(edgeV.begin(), edgeV.end(), 0);
    cout << "ktG(" << k << "-bitruss) have " << edgeV.size() << " edges " << endl;
    // cout << ktG.eIdToV.size() << endl;
    // cout << ktG.bitrussVal.size() << endl;
    cout << "start sorting weight" << endl;
    ktG.sort_weight_new(edgeV);
    cout << "end sorting weight" << endl;
    // edgeV = Tk

    // reset wedge counts
    vector<intV> numW;
    numW.resize(ktG.numT);
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;

    // 2-hop neighborhood size. Used to select which vertex to start from
    vector<intE> hop2Size(ktG.numT, 0);
    for (intV i = 0; i < ktG.numT; i++)
        for (intV j = 0; j < ktG.deg[i]; j++)
            hop2Size[i] += ktG.deg[ktG.adj[i][j]];

    // has the edge been processed
    // vector<bool> isProcessed(ktG.numE, 0);

    // is the vertex in the neighborhood of the edge being peeled
    vector<intE> marked(ktG.numT, ktG.numE + 1);

    // start peeling
    intV finished = 0;
    vector<intV> hop2Neighs(std::max(ktG.realnumU, ktG.realnumV));
    intV hop2NeighsPtr = 0;

    vector<intE> &tipVal(ktG.butterflyCnt);

    intE peelEdgeNum = 0;
    intE smallest_index = 0;

    vector<int> inQueue(edgeV.size(), 0);
    vector<Edge> cur_community;
    cur_community.reserve(ktG.numE);
    vector<pair<double, vector<Edge>>> res;
    cout << "start peeling edge" << endl;

    queue<intE> mq;
    while (peelEdgeNum < edgeV.size())
    {
        // find the next smallest weight
        intE oe, re;
        intE qe = findstartEdge(smallest_index, edgeV, inQueue);
        double we = ktG.wtMap[qe];
        // cout << "qe = " << qe << " , we = " << we << endl;
        if (-1 == qe)
            break;

        //-------------------
        // Let Hk(i) be the maximal butterfly connected component of Tk that contains edge qe;
        // this part can be optimized
        cur_community.clear();
        res.push_back({we, cur_community});
        vector<intE> need_deleted;
        cout << "start finding ccb..." << endl;
        time1_start = getWallTime();
        get_cur_community_butterfly_connected2(ktG, inQueue, qe, res.back().second, need_deleted);
        time1_end = getWallTime();
        time_ccb += time1_end - time1_start;
        cout << "find one community..." << endl;
        //--------------------
        for (auto &deleted_e : need_deleted)
        {
            mq.push(deleted_e);
            inQueue[deleted_e] = 1;
        }
        // mq.push(qe);
        time2_start = getWallTime();
        while (!mq.empty())
        {
            oe = mq.front();
            mq.pop();
            peelEdgeNum++;
            // cout << peelEdgeNum << endl;
            intV u = ktG.eIdToV[oe].first;
            intV v = ktG.eIdToV[oe].second;
            if (hop2Size[u] > hop2Size[v])
                std::swap(u, v);

            // Find the butterfly for oe

            // Mark neighbors of v
            for (intV i = 0; i < ktG.deg[v]; i++)
            {
                intV neigh = ktG.adj[v][i];
                intE e3 = ktG.eId[v][i];
                if ((neigh == u) || (inQueue[e3] == 2))
                    continue;
                marked[neigh] = e3;
            }

            // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
            for (intV i = 0; i < ktG.deg[u]; i++)
            {
                intV neigh = ktG.adj[u][i];
                intE e1 = ktG.eId[u][i];
                intE e1Updates = 0;
                if ((neigh == v) || (inQueue[e1] == 2))
                    continue;
                // intV neighDeg;
                for (intV j = 0; j < ktG.deg[neigh]; j++)
                {
                    intV neighOfNeigh = ktG.adj[neigh][j];
                    intV e2 = ktG.eId[neigh][j];
                    if ((inQueue[e2] == 2) || (marked[neighOfNeigh] > ktG.numE))
                        continue;
                    if (numW[neighOfNeigh] == 0)
                        hop2Neighs[hop2NeighsPtr++] = neighOfNeigh;
                    numW[neighOfNeigh]++;
                    // here rep already exists butterfly
                    ++e1Updates;
                    if (inQueue[e2] == 0)
                    {
                        --tipVal[e2];
                        if (tipVal[e2] < k)
                        {
                            mq.push(e2);
                            inQueue[e2] = 1;
                        }
                    }
                }

                if (inQueue[e1] == 0)
                {
                    tipVal[e1] -= e1Updates;
                    if (tipVal[e1] < k)
                    {
                        mq.push(e1);
                        inQueue[e1] = 1;
                    }
                }
            }

            for (intV i = 0; i < hop2NeighsPtr; i++)
            {
                intE e3 = marked[hop2Neighs[i]];
                // assert(e3 < ktG.numE);
                if (inQueue[e3] == 0)
                {
                    tipVal[e3] -= numW[hop2Neighs[i]];
                    if (tipVal[e3] < k)
                    {
                        mq.push(e3);
                        inQueue[e3] = 1;
                    }
                }
                numW[hop2Neighs[i]] = 0;
            }
            // Reset 2-hop neighborhood
            hop2NeighsPtr = 0;

            // Reset marked neighbors of v
            for (intV i = 0; i < ktG.deg[v]; i++)
                marked[ktG.adj[v][i]] = ktG.numE + 1;

            // isProcessed[oe] = 1; // completely deleted
            inQueue[oe] = 2; // completely deleted
        }
        time2_end = getWallTime();
        time_peel += time2_end - time2_start;
    }

    for (auto &[w, v] : res)
    {
        cout << "weighted : " << w << " , community edge size : " << v.size() << endl;
    }
    cout << "the " << k << "- bitruss size :" << ktG.numE << endl;
    cout << "numEdgepeel = " << peelEdgeNum << endl;
    cout << "there are " << res.size() << " " << k << "-bitruss weighted communities" << endl;
    cout << "time cost for finding ccb  = " << time_ccb << endl;
    cout << "time cost for peeling edges  = " << time_peel << endl;
}

void top_r_bitruss_weighted2(BGraph &oG, intB k, intV r)
{
    vector<intE> edgeV;
    BGraph ktG;
    for (int i = k; i < oG.btMap.size(); i++)
    {
        edgeV.insert(edgeV.end(), oG.btMap[i].begin(), oG.btMap[i].end());
    }
    cout << "start computing maximal k-bitruss" << endl;
    oG.k_bitruss_compute(k, edgeV, ktG);
    cout << "end computing maximal k-bitruss" << endl;
    // sort edge in edgeV  according to weight
    edgeV.clear();
    edgeV.resize(ktG.eIdToV.size());
    iota(edgeV.begin(), edgeV.end(), 0);
    cout << "ktG(" << k << "-bitruss) have " << edgeV.size() << " edges " << endl;
    // cout << ktG.eIdToV.size() << endl;
    // cout << ktG.bitrussVal.size() << endl;
    cout << "start sorting weight" << endl;
    ktG.sort_weight_new(edgeV);
    cout << "end sorting weight" << endl;
    // edgeV = Tk

    // reset wedge counts
    vector<intV> numW;
    numW.resize(ktG.numT);
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;

    // 2-hop neighborhood size. Used to select which vertex to start from
    vector<intE> hop2Size(ktG.numT, 0);
    for (intV i = 0; i < ktG.numT; i++)
        for (intV j = 0; j < ktG.deg[i]; j++)
            hop2Size[i] += ktG.deg[ktG.adj[i][j]];

    // has the edge been processed
    // vector<bool> isProcessed(ktG.numE, 0);

    // is the vertex in the neighborhood of the edge being peeled
    vector<intE> marked(ktG.numT, ktG.numE + 1);

    // start peeling
    intV finished = 0;
    vector<intV> hop2Neighs(std::max(ktG.realnumU, ktG.realnumV));
    intV hop2NeighsPtr = 0;

    vector<intE> &tipVal(ktG.butterflyCnt);

    intE peelEdgeNum = 0;
    intE smallest_index = 0;

    vector<int> inQueue(edgeV.size(), 0);
    vector<Edge> cur_community;
    cur_community.reserve(ktG.numE);
    vector<pair<double, vector<Edge>>> res;
    cout << "start peeling edge" << endl;

    queue<intE> mq;
    while (peelEdgeNum < edgeV.size())
    {
        // find the next smallest weight
        intE oe, re;
        intE qe = findstartEdge(smallest_index, edgeV, inQueue);
        double we = ktG.wtMap[qe];
        // cout << "qe = " << qe << " , we = " << we << endl;
        if (-1 == qe)
            break;

        //-------------------
        // Let Hk(i) be the maximal butterfly connected component of Tk that contains edge qe;
        // this part can be optimized
        cur_community.clear();
        res.push_back({we, cur_community});
        vector<intE> need_deleted;
        cout << "start finding ccb..." << endl;
        time1_start = getWallTime();
        get_cur_community_butterfly_connected(ktG, inQueue, hop2Size, qe, res.back().second, need_deleted);
        time1_end = getWallTime();
        time_ccb += time1_end - time1_start;
        cout << "find one community..." << endl;
        //--------------------
        for (auto &deleted_e : need_deleted)
        {
            mq.push(deleted_e);
            inQueue[deleted_e] = 1;
        }
        // mq.push(qe);
        time2_start = getWallTime();
        while (!mq.empty())
        {
            oe = mq.front();
            mq.pop();
            peelEdgeNum++;
            // cout << peelEdgeNum << endl;
            intV u = ktG.eIdToV[oe].first;
            intV v = ktG.eIdToV[oe].second;
            if (hop2Size[u] > hop2Size[v])
                std::swap(u, v);

            // Find the butterfly for oe

            // Mark neighbors of v
            for (intV i = 0; i < ktG.deg[v]; i++)
            {
                intV neigh = ktG.adj[v][i];
                intE e3 = ktG.eId[v][i];
                if ((neigh == u) || (inQueue[e3] == 2))
                    continue;
                marked[neigh] = e3;
            }

            // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
            for (intV i = 0; i < ktG.deg[u]; i++)
            {
                intV neigh = ktG.adj[u][i];
                intE e1 = ktG.eId[u][i];
                intE e1Updates = 0;
                if ((neigh == v) || (inQueue[e1] == 2))
                    continue;
                // intV neighDeg;
                for (intV j = 0; j < ktG.deg[neigh]; j++)
                {
                    intV neighOfNeigh = ktG.adj[neigh][j];
                    intV e2 = ktG.eId[neigh][j];
                    if ((inQueue[e2] == 2) || (marked[neighOfNeigh] > ktG.numE))
                        continue;
                    if (numW[neighOfNeigh] == 0)
                        hop2Neighs[hop2NeighsPtr++] = neighOfNeigh;
                    numW[neighOfNeigh]++;
                    // here rep already exists butterfly
                    ++e1Updates;
                    if (inQueue[e2] == 0)
                    {
                        --tipVal[e2];
                        if (tipVal[e2] < k)
                        {
                            mq.push(e2);
                            inQueue[e2] = 1;
                        }
                    }
                }

                if (inQueue[e1] == 0)
                {
                    tipVal[e1] -= e1Updates;
                    if (tipVal[e1] < k)
                    {
                        mq.push(e1);
                        inQueue[e1] = 1;
                    }
                }
            }

            for (intV i = 0; i < hop2NeighsPtr; i++)
            {
                intE e3 = marked[hop2Neighs[i]];
                // assert(e3 < ktG.numE);
                if (inQueue[e3] == 0)
                {
                    tipVal[e3] -= numW[hop2Neighs[i]];
                    if (tipVal[e3] < k)
                    {
                        mq.push(e3);
                        inQueue[e3] = 1;
                    }
                }
                numW[hop2Neighs[i]] = 0;
            }
            // Reset 2-hop neighborhood
            hop2NeighsPtr = 0;

            // Reset marked neighbors of v
            for (intV i = 0; i < ktG.deg[v]; i++)
                marked[ktG.adj[v][i]] = ktG.numE + 1;

            // isProcessed[oe] = 1; // completely deleted
            inQueue[oe] = 2; // completely deleted
        }
        time2_end = getWallTime();
        time_peel += time2_end - time2_start;
    }

    for (auto &[w, v] : res)
    {
        cout << "weighted : " << w << " , community edge size : " << v.size() << endl;
    }
    cout << "the " << k << "- bitruss size :" << ktG.numE << endl;
    cout << "numEdgepeel = " << peelEdgeNum << endl;
    cout << "there are " << res.size() << " " << k << "-bitruss weighted communities" << endl;
    cout << "time cost for finding ccb  = " << time_ccb << endl;
    cout << "time cost for peeling edges  = " << time_peel << endl;
}

void construct(BGraph &Gt, vector<intE> &edgeV, int l, intB k, double threshold, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, vector<pair<double, vector<Edge>>> &res, intV r)
{
    // Gt = edgeV[0:l]
    // compute k-bitruss of Gt
    BGraph Gk;
    BGraph Gres;
    vector<pair<Edge, pair<double, intB>>> tempEdge; //[0,l]

    for (int i = 0; i <= l; i++)
    {
        intE e = edgeV[i];
        Edge edge = Gt.eIdtoEdge(e, Gt.labelsToV); // edge =  (u,v)
        pair<double, intB> pb = {Gt.wtMap[e], 0};
        edge.second -= Gt.numU;
        tempEdge.push_back(make_pair(edge, pb));
    }
    Gk.build_by_edge(tempEdge);
    decompose(Gk);
    Gk.init_btmap();
    Gk.init_weightmap();
    vector<intE> edgeV2;
    for (int i = k; i < Gk.btMap.size(); i++)
    {
        edgeV2.insert(edgeV2.end(), Gk.btMap[i].begin(), Gk.btMap[i].end());
    }
    // cout << "compute k-bitruss " << endl;
    Gk.k_bitruss_compute(k, edgeV2, Gres, true);
    cout << "Gres.Edge size() = " << Gres.numE << endl;

    // cout << "compute keyEdge of Gres " << endl;
    computeKeyEdge(k, Gres, keyEdge, cvsEdge, threshold);
    for (int i = 0; i < keyEdge.size(); i++)
    {
        double wq = Gres.wtMap[keyEdge[i][0]];
        cout << "i = " << i << " , wq : " << wq << endl;
        cout << "cvsEdge.size() = " << cvsEdge.size() << endl;
    }
    enumerateCommunities(Gres, edgeV, keyEdge, cvsEdge, res, r); // output communities
    Gres.destroy_unionButterflty();
}

void construct2(BGraph &Gt, vector<intE> &edgeV, vector<int> &isDeleted, int l, intB k, double threshold, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, vector<pair<double, vector<Edge>>> &res, intV r)
{
    // Gt = edgeV[0:l]
    // compute k-bitruss of Gt
    // isDeleted rep. edges for Gt
    for (int i = 0; i <= l; i++)
    {
        isDeleted[edgeV[i]] = 0;
    }
    for (int i = l + 1; i < edgeV.size(); i++)
    {
        isDeleted[edgeV[i]] = 2;
    }
    // 1. compute k-bitruss for Gt ,and butterflyCnt for edge,and bf_union
    intE numpeel = Gt.k_bitruss_new(isDeleted, k);
    // 2. comupte keyEdge and cvsEdge for k-bitruss
    computeKeyEdge2(k, Gt, keyEdge, cvsEdge, threshold, isDeleted, l + 1 - numpeel);
    // 3. enumerate communities

    // 4.
#if 0
    for (int i = 0; i < keyEdge.size(); i++)
    {
        double wq = Gt.wtMap[keyEdge[i][0]];
        cout << "i = " << i << " , wq : " << wq << endl;
        cout << "keyEdge[i].size() = " << keyEdge[i].size() << endl;
        cout << "cvsEdge.size() = " << cvsEdge.size() << endl;
    }
#endif
}

void union_find_bfcc(BGraph &Gres, vector<intE> &edgeV, intE smallest_index, vector<int> &inQueue, vector<intE> &deletedEdgeV)
{
    intE cure = edgeV[smallest_index];
    double w = Gres.wtMap[cure];
    deletedEdgeV.emplace_back(cure);

    for (int i = smallest_index + 1; i < edgeV.size(); i++)
    {
        if (Gres.wtMap[edgeV[i]] != w)
            break;

        if (inQueue[edgeV[i]] != 2 && Gres.butterflyUnion->is_same(edgeV[i], cure))
        {
            deletedEdgeV.emplace_back(edgeV[i]);
        }
    }
    return;
}

void computeKeyEdge(intB k, BGraph &Gres, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, double threshold)
{
    vector<intE> GkedgeV;
    GkedgeV.resize(Gres.eIdToV.size());
    iota(GkedgeV.begin(), GkedgeV.end(), 0);
    Gres.sort_weight_new(GkedgeV);
    // reset wedge counts
    vector<intV> numW;
    numW.resize(Gres.numT);
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;

    // 2-hop neighborhood size. Used to select which vertex to start from
    vector<intE> hop2Size(Gres.numT, 0);
    for (intV i = 0; i < Gres.numT; i++)
        for (intV j = 0; j < Gres.deg[i]; j++)
            hop2Size[i] += Gres.deg[Gres.adj[i][j]];

    // has the edge been processed
    // vector<bool> isProcessed(ktG.numE, 0);

    // is the vertex in the neighborhood of the edge being peeled
    vector<intE> marked(Gres.numT, Gres.numE + 1);

    // start peeling
    intV finished = 0;
    vector<intV> hop2Neighs(std::max(Gres.realnumU, Gres.realnumV));
    intV hop2NeighsPtr = 0;

    vector<intE> &tipVal(Gres.butterflyCnt);

    intE peelEdgeNum = 0;
    intE smallest_index = 0;

    vector<int> inQueue(GkedgeV.size(), 0);

    // vector<Edge> cur_community;
    // cur_community.reserve(Gres.numE);
    // vector<pair<double, vector<Edge>>> res;
    int keyID = 0;
    queue<intE> mq;
    while (peelEdgeNum < GkedgeV.size())
    {
        // findintE oe, re;
        intE oe, re;
        intE qe = findstartEdge(smallest_index, GkedgeV, inQueue); // need butterfly connceted  edge weight ==we
        //---------------
        // find butterfly connceted edge whose weight ==we
        vector<intE> deletedEdgeV;
        if (nullptr == Gres.butterflyUnion)
        {
            // cout << "unionBF failed" << endl;
            exit(0);
        }
        else
        {
            // cout << "unionBF ok" << endl;
            union_find_bfcc(Gres, GkedgeV, smallest_index, inQueue, deletedEdgeV);
        }
        //---------------

        double we = Gres.wtMap[qe];
        if (-1 == qe || we > threshold || areDoublesEqual(we, threshold))
            break;
        cout << "qe = " << qe << " the weight = " << Gres.wtMap[qe] << endl;
        keyEdge.emplace_back(vector<intE>());
        for (auto &delete_e : deletedEdgeV)
        {
            keyEdge[keyID].emplace_back(delete_e);
            mq.push(delete_e);
            inQueue[delete_e] = 1;
        }
        ++keyID;
        while (!mq.empty())
        {
            oe = mq.front();
            mq.pop();
            peelEdgeNum++;
            // cout << peelEdgeNum << endl;
            intV u = Gres.eIdToV[oe].first;
            intV v = Gres.eIdToV[oe].second;
            if (hop2Size[u] > hop2Size[v])
                std::swap(u, v);

            // Find the butterfly for oe

            // Mark neighbors of v
            for (intV i = 0; i < Gres.deg[v]; i++)
            {
                intV neigh = Gres.adj[v][i];
                intE e3 = Gres.eId[v][i];
                if ((neigh == u) || (inQueue[e3] == 2))
                    continue;
                marked[neigh] = e3;
            }

            // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
            for (intV i = 0; i < Gres.deg[u]; i++)
            {
                intV neigh = Gres.adj[u][i];
                intE e1 = Gres.eId[u][i];
                intE e1Updates = 0;
                if ((neigh == v) || (inQueue[e1] == 2))
                    continue;
                // intV neighDeg;
                for (intV j = 0; j < Gres.deg[neigh]; j++)
                {
                    intV neighOfNeigh = Gres.adj[neigh][j];
                    intV e2 = Gres.eId[neigh][j];
                    if ((inQueue[e2] == 2) || (marked[neighOfNeigh] > Gres.numE))
                        continue;
                    if (numW[neighOfNeigh] == 0)
                        hop2Neighs[hop2NeighsPtr++] = neighOfNeigh;
                    numW[neighOfNeigh]++;
                    // here rep already exists butterfly
                    ++e1Updates;
                    if (inQueue[e2] == 0)
                    {
                        --tipVal[e2];
                        if (tipVal[e2] < k)
                        {
                            mq.push(e2);
                            inQueue[e2] = 1;
                        }
                    }
                }

                if (inQueue[e1] == 0)
                {
                    tipVal[e1] -= e1Updates;
                    if (tipVal[e1] < k)
                    {
                        mq.push(e1);
                        inQueue[e1] = 1;
                    }
                }
            }

            for (intV i = 0; i < hop2NeighsPtr; i++)
            {
                intE e3 = marked[hop2Neighs[i]];
                // assert(e3 < ktG.numE);
                if (inQueue[e3] == 0)
                {
                    tipVal[e3] -= numW[hop2Neighs[i]];
                    if (tipVal[e3] < k)
                    {
                        mq.push(e3);
                        inQueue[e3] = 1;
                    }
                }
                numW[hop2Neighs[i]] = 0;
            }
            // Reset 2-hop neighborhood
            hop2NeighsPtr = 0;

            // Reset marked neighbors of v
            for (intV i = 0; i < Gres.deg[v]; i++)
                marked[Gres.adj[v][i]] = Gres.numE + 1;

            // isProcessed[oe] = 1; // completely deleted
            inQueue[oe] = 2; // completely deleted
            cvsEdge.emplace_back(oe);
        }
    }
}

void computeKeyEdge2(intB k, BGraph &Gres, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, double threshold, vector<int> &inQueue, intE numEdgebitruss)
{
    vector<intE> GkedgeV;
    GkedgeV.resize(Gres.eIdToV.size());
    iota(GkedgeV.begin(), GkedgeV.end(), 0);
    Gres.sort_weight_new(GkedgeV);
    // reset wedge counts
    vector<intV> numW;
    numW.resize(Gres.numT);
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;

    // 2-hop neighborhood size. Used to select which vertex to start from
    vector<intE> hop2Size(Gres.numT, 0);
    for (intV i = 0; i < Gres.numT; i++)
        for (intV j = 0; j < Gres.deg[i]; j++)
            hop2Size[i] += Gres.deg[Gres.adj[i][j]];

    // has the edge been processed
    // vector<bool> isProcessed(ktG.numE, 0);

    // is the vertex in the neighborhood of the edge being peeled
    vector<intE> marked(Gres.numT, Gres.numE + 1);

    // start peeling
    intV finished = 0;
    vector<intV> hop2Neighs(std::max(Gres.realnumU, Gres.realnumV));
    intV hop2NeighsPtr = 0;

    vector<intE> &tipVal(Gres.butterflyCnt);

    intE peelEdgeNum = 0;
    intE smallest_index = 0;
    vector<Edge> cur_community;
    vector<pair<double, vector<Edge>>> res;
    // vector<Edge> cur_community;
    // cur_community.reserve(Gres.numE);
    // vector<pair<double, vector<Edge>>> res;
    int keyID = 0;
    queue<intE> mq;
    while (peelEdgeNum < numEdgebitruss)
    {
        // findintE oe, re;
        intE oe, re;
        intE qe = findstartEdge(smallest_index, GkedgeV, inQueue); // need butterfly connceted  edge weight ==we
        double we = Gres.wtMap[qe];
        if (-1 == qe || we > threshold || areDoublesEqual(we, threshold))
            break;
        //---------------
        // find butterfly connceted edge whose weight ==we
        vector<intE> deletedEdgeV;
        cur_community.clear();
        res.push_back({we, cur_community});
        get_cur_community_butterfly_connected(Gres, inQueue, hop2Size, qe, res.back().second, deletedEdgeV);
        cout << "res.we :" << res.back().first << endl;
        cout << "res.size() :" << res.back().second.size() << endl;
#if 0
        if (nullptr == Gres.butterflyUnion)
        {
            // cout << "unionBF failed" << endl;
            exit(0);
        }
        else
        {
            // cout << "unionBF ok" << endl;
            union_find_bfcc(Gres, GkedgeV, smallest_index, inQueue, deletedEdgeV);
        }
        //---------------
#endif
        // cout << "qe = " << qe << " the weight = " << we << endl;
        keyEdge.emplace_back(vector<intE>());
        for (auto &delete_e : deletedEdgeV)
        {
            keyEdge[keyID].emplace_back(delete_e);
            mq.push(delete_e);
            inQueue[delete_e] = 1;
        }
        ++keyID;
        while (!mq.empty())
        {
            oe = mq.front();
            mq.pop();
            peelEdgeNum++;
            // cout << peelEdgeNum << endl;
            intV u = Gres.eIdToV[oe].first;
            intV v = Gres.eIdToV[oe].second;
            if (hop2Size[u] > hop2Size[v])
                std::swap(u, v);

            // Find the butterfly for oe

            // Mark neighbors of v
            for (intV i = 0; i < Gres.deg[v]; i++)
            {
                intV neigh = Gres.adj[v][i];
                intE e3 = Gres.eId[v][i];
                if ((neigh == u) || (inQueue[e3] == 2))
                    continue;
                marked[neigh] = e3;
            }

            // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
            for (intV i = 0; i < Gres.deg[u]; i++)
            {
                intV neigh = Gres.adj[u][i];
                intE e1 = Gres.eId[u][i];
                intE e1Updates = 0;
                if ((neigh == v) || (inQueue[e1] == 2))
                    continue;
                // intV neighDeg;
                for (intV j = 0; j < Gres.deg[neigh]; j++)
                {
                    intV neighOfNeigh = Gres.adj[neigh][j];
                    intV e2 = Gres.eId[neigh][j];
                    if ((inQueue[e2] == 2) || (marked[neighOfNeigh] > Gres.numE))
                        continue;
                    if (numW[neighOfNeigh] == 0)
                        hop2Neighs[hop2NeighsPtr++] = neighOfNeigh;
                    numW[neighOfNeigh]++;
                    // here rep already exists butterfly
                    ++e1Updates;
                    if (inQueue[e2] == 0)
                    {
                        --tipVal[e2];
                        if (tipVal[e2] < k)
                        {
                            mq.push(e2);
                            inQueue[e2] = 1;
                        }
                    }
                }

                if (inQueue[e1] == 0)
                {
                    tipVal[e1] -= e1Updates;
                    if (tipVal[e1] < k)
                    {
                        mq.push(e1);
                        inQueue[e1] = 1;
                    }
                }
            }

            for (intV i = 0; i < hop2NeighsPtr; i++)
            {
                intE e3 = marked[hop2Neighs[i]];
                // assert(e3 < ktG.numE);
                if (inQueue[e3] == 0)
                {
                    tipVal[e3] -= numW[hop2Neighs[i]];
                    if (tipVal[e3] < k)
                    {
                        mq.push(e3);
                        inQueue[e3] = 1;
                    }
                }
                numW[hop2Neighs[i]] = 0;
            }
            // Reset 2-hop neighborhood
            hop2NeighsPtr = 0;

            // Reset marked neighbors of v
            for (intV i = 0; i < Gres.deg[v]; i++)
                marked[Gres.adj[v][i]] = Gres.numE + 1;

            // isProcessed[oe] = 1; // completely deleted
            inQueue[oe] = 2; // completely deleted
            cvsEdge.emplace_back(oe);
        }
    }
}

void top_r_bitruss_weighted_local(BGraph &oG, intB k, intV r)
{
    vector<intE> edgeV;
    BGraph ktG;
    for (int i = k; i < oG.btMap.size(); i++)
    {
        edgeV.insert(edgeV.end(), oG.btMap[i].begin(), oG.btMap[i].end());
    }
    cout << "start computing maximal k-bitruss" << endl;
    oG.k_bitruss_compute(k, edgeV, ktG);
    cout << "end computing maximal k-bitruss" << endl;
    // sort edge in edgeV according to weight
    edgeV.clear();
    edgeV.resize(ktG.eIdToV.size());
    iota(edgeV.begin(), edgeV.end(), 0);
    cout << "ktG(" << k << "-bitruss) have " << edgeV.size() << " edges " << endl;
    // cout << ktG.eIdToV.size() << endl;
    // cout << ktG.bitrussVal.size() << endl;
    cout << "start sorting weight" << endl;
    ktG.sort_weight_descending(edgeV); // sort weight by descending order
    cout << "end sorting weight" << endl;
    // edgeV = Tk

    // compute largest weight t1 such that  Gt1 contain a k-bitruss weighted community
    int i = 1;
    vector<double> t;
    t.emplace_back(ktG.wtMap[edgeV[0]] + 1); // make t[0] is a value not exists in G.
    // t[0] means the largest edge weight in ktG
    intE firstEdgeid = compute_init_weight(ktG, edgeV, k);
    intE firstEdge = edgeV[firstEdgeid];
    cout << "firstEdgeid = " << firstEdgeid << endl;
    cout << "firstEdge = " << firstEdge << endl;
    double t_start = ktG.wtMap[firstEdge];
    t.emplace_back(t_start);
    vector<pair<double, vector<Edge>>> res;
    int ans = 0;
    while (1)
    {
        vector<vector<intE>> keyEdge;
        vector<intE> cvsEdge;
        cout << "threshold =  " << t[i - 1] << endl;
        construct(ktG, edgeV, firstEdgeid, k, t[i - 1], keyEdge, cvsEdge, res, r);
        // cout << "keyEdge :";
        // print2DVec(keyEdge);
        // cout << "cvsEdge :";
        // printVec(cvsEdge);
        ans += keyEdge.size();

        // enumerateCommunities(ktG, edgeV, keyEdge, cvsEdge, res, r); // output communities
        // if (ans >= r)
        //     break;
        // if (res.size() >= r)
        //     break;

        if (firstEdgeid == edgeV.size() - 1)
            break;

        // find the next t
        firstEdgeid = compute_next_weight(ktG, edgeV, firstEdgeid);
        firstEdge = edgeV[firstEdgeid];
        t_start = ktG.wtMap[firstEdge];
        t.emplace_back(t_start);
        ++i;
    }
    cout << "ans = " << ans << endl;
}

void top_r_bitruss_weighted_local2(BGraph &oG, intB k, intV r)
{
    vector<intE> edgeV;
    BGraph ktG;
    for (int i = k; i < oG.btMap.size(); i++)
    {
        edgeV.insert(edgeV.end(), oG.btMap[i].begin(), oG.btMap[i].end());
    }
    cout << "start computing maximal k-bitruss" << endl;
    oG.k_bitruss_compute(k, edgeV, ktG);
    cout << "end computing maximal k-bitruss" << endl;
    // sort edge in edgeV according to weight
    edgeV.clear();
    edgeV.resize(ktG.eIdToV.size());
    iota(edgeV.begin(), edgeV.end(), 0);
    cout << "ktG(" << k << "-bitruss) have " << edgeV.size() << " edges " << endl;
    // cout << ktG.eIdToV.size() << endl;
    // cout << ktG.bitrussVal.size() << endl;
    cout << "start sorting weight" << endl;
    ktG.sort_weight_descending(edgeV); // sort weight by descending order
    cout << "end sorting weight" << endl;
    // edgeV = Tk

    // compute largest weight t1 such that  Gt1 contain a k-bitruss weighted community
    int i = 1;
    vector<double> t;
    t.emplace_back(ktG.wtMap[edgeV[0]] + 1); // make t[0] is a value not exists in G.
    // t[0] means the largest edge weight in ktG
    double init_weight_start = getWallTime();
    intE firstEdgeid = compute_init_weight(ktG, edgeV, k);
    double init_weight_end = getWallTime();
    cout << " the init weight time :" << init_weight_end - init_weight_start << " sec" << endl;
    intE firstEdge = edgeV[firstEdgeid];
    cout << "firstEdgeid = " << firstEdgeid << endl;
    cout << "firstEdge = " << firstEdge << endl;
    double t_start = ktG.wtMap[firstEdge];
    t.emplace_back(t_start);
    vector<int> isDeleted(ktG.numE); // 2 rep. the edge is deleted
    //edgeV[0:firstEdgeid] set isDeleted as 0
    vector<pair<double, vector<Edge>>> res;
    int ans = 0;
    while (1)
    {
        vector<vector<intE>> keyEdge;
        vector<intE> cvsEdge;
        // cout << "threshold =  " << t[i - 1] << endl;
        construct2(ktG, edgeV, isDeleted, firstEdgeid, k, t[i - 1], keyEdge, cvsEdge, res, r);
        // cout << "keyEdge :";
        // print2DVec(keyEdge);
        // cout << "cvsEdge :";
        // printVec(cvsEdge);
        ans += keyEdge.size();

        // enumerateCommunities(ktG, edgeV, keyEdge, cvsEdge, res, r); // output communities
        // if (ans >= r)
        //     break;
        // if (res.size() >= r)
        //     break;

        if (firstEdgeid == edgeV.size() - 1)
            break;

        // find the next t
        firstEdgeid = compute_next_weight(ktG, edgeV, firstEdgeid);
        firstEdge = edgeV[firstEdgeid];
        t_start = ktG.wtMap[firstEdge];
        t.emplace_back(t_start);
        ++i;
    }
    cout << "ans = " << ans << endl;
}

bool kbitruss_verify(BGraph &ktG, vector<intE> &edgeV, intB k, intE mid)
{
    // verify edgeV[0:mid] is whether a k-bitruss
    int count = 0;
    vector<Edge> tempEdge;
    tempEdge.reserve(edgeV.size());
    for (intE e : edgeV)
    {
        if (count > mid)
            break;
        Edge edge = ktG.eIdtoEdge(e, ktG.labelsToV); // edge =  (u,v)
        edge.second -= ktG.numU;
        tempEdge.emplace_back(edge);
        count++;
    }
    BGraph tempG;
    tempG.build_by_edge2(tempEdge);
    return kb_decompose(tempG, k);
}

intE compute_next_weight(BGraph &ktG, vector<intE> &edgeV, intE firstEdgeid)
{
    /*
        make edgeV[0:nextEdgeid] is 2 sizeof  edgeV[0:firstEdgeid]
    */
    intE nextEdgeid = 2 * firstEdgeid;
    if (nextEdgeid >= edgeV.size() - 1)
        return edgeV.size() - 1;

    double w = ktG.wtMap[edgeV[nextEdgeid]];
    while (nextEdgeid < edgeV.size())
    {
        if (areDoublesEqual(ktG.wtMap[edgeV[nextEdgeid]], w))
            nextEdgeid++;
        else
            break;
    }
    return nextEdgeid - 1;
}

intE compute_init_weight(BGraph &ktG, vector<intE> &edgeV, intB k)
{
    // Gt_start must be a k-bitruss own largest weight
    auto p = findMinSumFactors(k);
    intE a = p.first + 1;
    intE b = p.second + 1;
    intE numEdge = a * b; // the k-bitruss have at least numEdge edges
    intE l = numEdge;
    intE r = edgeV.size(); // edgeV own descending order
    while (l < r)
    { // [l,r)  // edge is on left of l
        int mid = l + (r - l) / 2;
        if (!kbitruss_verify(ktG, edgeV, k, mid))
            l = mid + 1;
        else
            r = mid;
    }
    // l is the ans
    // but now the edgeV[0,l] may be not a maximal weighted community
    // cout << "l = " << l << endl;
    intE e = edgeV[l];
    double w = ktG.wtMap[e];
    while (l < edgeV.size())
    {
        if (areDoublesEqual(ktG.wtMap[edgeV[l]], w))
            l++;
        else
            break;
    }
    return l - 1;
}

void enumerateCommunities(BGraph &ktG, vector<intE> &edgeV, vector<vector<intE>> &keyEdge, vector<intE> &cvsEdge, vector<pair<double, vector<Edge>>> &res, intV r)
{
    vector<vector<intE>> bfn(1);
    // construct invertIndex for keyEdge
    vector<intE> keyInvertIndex(ktG.numE, 0);
    int order = 1;
    for (int i = keyEdge.size() - 1; i >= 0; i--)
    {
        vector<intE> &keSet = keyEdge[i];
        for (int j = 0; j < keSet.size(); j++)
        {
            keyInvertIndex[keSet[j]] = order;
        }
        order++;
    }

    for (int i = keyEdge.size() - 1; i >= 0; i--)
    {
        vector<intE> &keSet = keyEdge[i];
        res.emplace_back();
        bfn.emplace_back();
        int cID = res.size() - 1;
        intE statrEdge = keSet[0];
        int startorder = keyInvertIndex[statrEdge];
        int j = 0;
        for (; j < cvsEdge.size(); j++)
        {
            if (cvsEdge[j] == statrEdge)
                break;
        }
        for (; j < cvsEdge.size(); j++)
        {
            intE curE = cvsEdge[j];
            if (keyInvertIndex[curE] > 0 && keyInvertIndex[curE] != startorder)
                break;
            bfn[startorder].emplace_back(curE); // bfn means the initial edges of community
            // v2key.......
        }

        for (int k = 0; k < bfn[startorder].size(); k++)
        {
            intE curE = bfn[startorder][k];
            // find butterfly for curE
            // if the butterfly edge belongs to other community
        }
    }
}