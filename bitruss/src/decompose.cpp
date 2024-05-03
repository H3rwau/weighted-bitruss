#include "decompose.hpp"
#include "utils.hpp"
#include "kheap.hpp"
#include "time.hpp"

void label_edges(BGraph &G)
{

    std::unordered_map<uint64_t, intE> labels;
    labels.reserve(2 * G.numE);
    intE currLabel = 0;
    for (intV i = 0; i < G.numT; i++)
    {
        intV deg = 0;
        std::vector<intV> &neighList = G.get_neigh(i, deg);
        for (intV j = 0; j < deg; j++)
        {
            intV neigh = neighList[j];
            if (neigh < i)
            {
                uint64_t key = ((uint64_t)i) * ((uint64_t)G.numT) + ((uint64_t)neigh);
                labels[key] = currLabel++;
            }
            else
                break;
        }
    }

    G.eId.resize(G.numT);
    for (intV i = 0; i < G.numT; i++)
    {
        intV deg = 0;
        std::vector<intV> &neighList = G.get_neigh(i, deg);
        G.eId[i].resize(deg);
        for (intV j = 0; j < deg; j++)
        {
            intV neigh = neighList[j];
            uint64_t key = ((uint64_t)std::max(i, neigh)) * ((uint64_t)G.numT) + ((uint64_t)std::min(i, neigh));
            G.eId[i][j] = labels[key];
        }
    }
}

void count_per_edge3(BGraph &G, std::vector<intE> &opCnt, std::vector<intV> &wedgeCnt, vector<int> &isDeleted)
{
    if (opCnt.size() != G.numE)
        opCnt.resize(G.numE);
    for (intV i = 0; i < G.numE; i++)
        opCnt[i] = 0;
    std::vector<intV> &numW = wedgeCnt;
    std::vector<intV> hop2Neighs(std::max(G.numU, G.numV));
    intV numHop2Neighs = 0;
    for (intV i = 0; i < G.numT; i++)
    {
        std::vector<intV> &neighList = G.adj[i];
        // count wedges
        for (intV j = 0; j < G.deg[i]; j++)
        {
            intV neigh = neighList[j];
            intE e1 = G.eId[i][j];
            if (isDeleted[e1] == 2)
                continue;
            std::vector<intV> &neighOfNeighList = G.adj[neigh];
            for (intV k = 0; k < G.deg[neigh]; k++)
            {
                intV neighOfNeigh = neighOfNeighList[k];
                intE e2 = G.eId[neigh][k];
                if (isDeleted[e2] == 2)
                    continue;
                if ((neighOfNeigh >= neigh) || (neighOfNeigh >= i))
                    break;
                if (numW[neighOfNeigh] == 0)
                    hop2Neighs[numHop2Neighs++] = neighOfNeigh;
                numW[neighOfNeigh]++;
            }
        }

        for (intV j = 0; j < G.deg[i]; j++)
        {
            intE e1 = G.eId[i][j];
            if (isDeleted[e1] == 2)
                continue;
            intV neigh = neighList[j];
            std::vector<intV> &neighOfNeighList = G.adj[neigh];
            intB locSum = 0;
            for (intV k = 0; k < G.deg[neigh]; k++)
            {
                intE e2 = G.eId[neigh][k];
                if (isDeleted[e2] == 2)
                    continue;
                intV neighOfNeigh = neighOfNeighList[k];
                if ((neighOfNeigh >= neigh) || (neighOfNeigh >= i))
                    break;
                if (numW[neighOfNeigh] < 2)
                    continue;
                intB butterflies = numW[neighOfNeigh] - 1;
                locSum += butterflies;
                opCnt[e2] += butterflies;
            }
            opCnt[e1] += locSum;
        }

        for (intV j = 0; j < numHop2Neighs; j++)
            numW[hop2Neighs[j]] = 0;
        numHop2Neighs = 0;
    }
}

void count_per_edge(BGraph &G, std::vector<intE> &opCnt, std::vector<intV> &wedgeCnt)
{
    if (opCnt.size() != G.numE)
        opCnt.resize(G.numE);
    for (intV i = 0; i < G.numE; i++)
        opCnt[i] = 0;
    std::vector<intV> &numW = wedgeCnt;
    std::vector<intV> hop2Neighs(std::max(G.numU, G.numV));
    intV numHop2Neighs = 0;
    for (intV i = 0; i < G.numT; i++)
    {
        std::vector<intV> &neighList = G.adj[i];
        // count wedges
        for (intV j = 0; j < G.deg[i]; j++)
        {
            intV neigh = neighList[j];
            std::vector<intV> &neighOfNeighList = G.adj[neigh];
            for (intV k = 0; k < G.deg[neigh]; k++)
            {
                intV neighOfNeigh = neighOfNeighList[k];
                if ((neighOfNeigh >= neigh) || (neighOfNeigh >= i))
                    break;
                if (numW[neighOfNeigh] == 0)
                    hop2Neighs[numHop2Neighs++] = neighOfNeigh;
                numW[neighOfNeigh]++;
            }
        }

        for (intV j = 0; j < G.deg[i]; j++)
        {
            intE e1 = G.eId[i][j];
            intV neigh = neighList[j];
            std::vector<intV> &neighOfNeighList = G.adj[neigh];
            intB locSum = 0;
            for (intV k = 0; k < G.deg[neigh]; k++)
            {
                intE e2 = G.eId[neigh][k];
                intV neighOfNeigh = neighOfNeighList[k];
                if ((neighOfNeigh >= neigh) || (neighOfNeigh >= i))
                    break;
                if (numW[neighOfNeigh] < 2)
                    continue;
                intB butterflies = numW[neighOfNeigh] - 1;
                locSum += butterflies;
                opCnt[e2] += butterflies;
            }
            opCnt[e1] += locSum;
        }

        for (intV j = 0; j < numHop2Neighs; j++)
            numW[hop2Neighs[j]] = 0;
        numHop2Neighs = 0;
    }
}

void union_BF(BGraph &G, vector<int> &inQueue, std::vector<intV> &wedgeCnt)
{
    G.init_unionButterflty();
    // cout << "union init" << endl;
    std::vector<intV> &numW = wedgeCnt;
    std::vector<intV> hop2Neighs(std::max(G.numU, G.numV));
    intV numHop2Neighs = 0;
    // unordered_map<intV, vector<intE>> bfEdge;
    vector<vector<intE>> bfEdge(G.numT);
    for (intV i = 0; i < G.numT; i++)
    {
        // cout << "i = " << i << endl;
        std::vector<intV> &neighList = G.adj[i];
        // count wedges
        for (intV j = 0; j < G.deg[i]; j++)
        {
            intV neigh = neighList[j];
            intE e1 = G.eId[i][j];
            if (inQueue[e1] == 2)
                continue;
            std::vector<intV> &neighOfNeighList = G.adj[neigh];
            for (intV k = 0; k < G.deg[neigh]; k++)
            {
                intV neighOfNeigh = neighOfNeighList[k];
                intE e2 = G.eId[neigh][k];
                if (inQueue[e2] == 2)
                    continue;
                if ((neighOfNeigh >= neigh) || (neighOfNeigh >= i))
                    break;
                if (numW[neighOfNeigh] == 0)
                    hop2Neighs[numHop2Neighs++] = neighOfNeigh;
                numW[neighOfNeigh]++;
                if (!bfEdge[neighOfNeigh].empty())
                {
                    G.butterflyUnion->to_union(e1, bfEdge[neighOfNeigh].back());
                    G.butterflyUnion->to_union(e2, bfEdge[neighOfNeigh].back());
                }
                else
                {
                    G.butterflyUnion->to_union(e1, e2);
                }
                bfEdge[neighOfNeigh].emplace_back(e1);
                bfEdge[neighOfNeigh].emplace_back(e2);
            }
        }

        for (intV j = 0; j < numHop2Neighs; j++)
        {
            numW[hop2Neighs[j]] = 0;
            bfEdge[hop2Neighs[j]].clear();
        }
        numHop2Neighs = 0;
    }
}

void count_per_edge2(BGraph &G, std::vector<intE> &opCnt, std::vector<intV> &wedgeCnt)
{
    G.init_unionButterflty();
    // cout << "union init" << endl;
    if (opCnt.size() != G.numE)
        opCnt.resize(G.numE);
    for (intV i = 0; i < G.numE; i++)
        opCnt[i] = 0;
    std::vector<intV> &numW = wedgeCnt;
    std::vector<intV> hop2Neighs(std::max(G.numU, G.numV));
    intV numHop2Neighs = 0;
    vector<vector<intE>> bfEdge(G.numT);
    for (intV i = 0; i < G.numT; i++)
    {
        // cout << "i = " << i << endl;
        std::vector<intV> &neighList = G.adj[i];
        // count wedges
        for (intV j = 0; j < G.deg[i]; j++)
        {
            intV neigh = neighList[j];
            intE e1 = G.eId[i][j];
            std::vector<intV> &neighOfNeighList = G.adj[neigh];
            for (intV k = 0; k < G.deg[neigh]; k++)
            {
                intV neighOfNeigh = neighOfNeighList[k];
                intE e2 = G.eId[neigh][k];
                if ((neighOfNeigh >= neigh) || (neighOfNeigh >= i))
                    break;
                if (numW[neighOfNeigh] == 0)
                    hop2Neighs[numHop2Neighs++] = neighOfNeigh;
                numW[neighOfNeigh]++;
                if (!bfEdge[neighOfNeigh].empty())
                {
                    G.butterflyUnion->to_union(e1, bfEdge[neighOfNeigh].back());
                    G.butterflyUnion->to_union(e2, bfEdge[neighOfNeigh].back());
                }
                else
                {
                    G.butterflyUnion->to_union(e1, e2);
                }
                bfEdge[neighOfNeigh].emplace_back(e1);
                // bfEdge[neighOfNeigh].emplace_back(e2);
            }
        }

        for (intV j = 0; j < G.deg[i]; j++)
        {
            intE e1 = G.eId[i][j];
            intV neigh = neighList[j];
            std::vector<intV> &neighOfNeighList = G.adj[neigh];
            intB locSum = 0;
            for (intV k = 0; k < G.deg[neigh]; k++)
            {
                intE e2 = G.eId[neigh][k];
                intV neighOfNeigh = neighOfNeighList[k];
                if ((neighOfNeigh >= neigh) || (neighOfNeigh >= i))
                    break;
                if (numW[neighOfNeigh] < 2)
                    continue;
                intB butterflies = numW[neighOfNeigh] - 1;
                locSum += butterflies;
                opCnt[e2] += butterflies;
            }
            opCnt[e1] += locSum;
        }

        for (intV j = 0; j < numHop2Neighs; j++)
        {
            numW[hop2Neighs[j]] = 0;
            bfEdge[hop2Neighs[j]].clear();
        }
        numHop2Neighs = 0;
    }
}

void edgeId_to_vertices(BGraph &G, std::vector<std::pair<intV, intV>> &eIdToV)
{
    if (eIdToV.size() < G.numE)
        eIdToV.resize(G.numE);
    for (intV i = 0; i < G.numT; i++)
    {
        for (intV j = 0; j < G.deg[i]; j++)
        {
            intV neigh = G.adj[i][j];
            if (neigh >= i)
                break;
            intE eId = G.eId[i][j];
            eIdToV[eId] = std::make_pair(i, neigh);
            assert(neigh < G.numT);
        }
    }
}

void decompose(BGraph &G)
{
    double start = getWallTime();
    vector<intV> &labelsToVertex(G.labelsToV);
    G.sort_deg(labelsToVertex);
    vector<intV> vertexToLabels;
    invertMap(labelsToVertex, vertexToLabels);
    double sort_end = getWallTime();
    // printVec(vertexToLabels);
    G.reorder_in_place(vertexToLabels);
    double reorder_end = getWallTime();
    // printVec(vertexToLabels);

    label_edges(G);
    double label_end = getWallTime();

    std::vector<intE> &butterflyCnt(G.butterflyCnt);
    vector<intV> wedgeCnt(G.numT, 0);
    count_per_edge(G, butterflyCnt, wedgeCnt);
    intB totCnt = vecAccuSum<intB, intE>(butterflyCnt) / 4;
    // cout << "total butterfly : " << totCnt << endl;
    double count_butterfly_end = getWallTime();
    std::vector<intE> &tipVal(G.bitrussVal);
    tipVal = butterflyCnt;
    double copy_butterfly_end = getWallTime();

    // edge ID to vertices (u,v)
    std::vector<std::pair<intV, intV>> &eIdToV(G.eIdToV);
    edgeId_to_vertices(G, eIdToV);

    // init priority queue
    KHeap<intE, intE> queue(G.numE);
    for (intV i = 0; i < G.numE; i++)
        queue.update(i, tipVal[i]);

    // reset wedge counts
    std::vector<intV> &numW = wedgeCnt;
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;

    // 2-hop neighborhood size. Used to select which vertex to start from
    std::vector<intE> hop2Size(G.numT, 0);
    for (intV i = 0; i < G.numT; i++)
        for (intV j = 0; j < G.deg[i]; j++)
            hop2Size[i] += G.deg[G.adj[i][j]];

    // has the edge been processed
    std::vector<bool> isProcessed(G.numE, 0);
    // is the vertex in the neighborhood of the edge being peeled
    std::vector<intE> marked(G.numT, G.numE + 1);

    // start peeling
    std::vector<intV> hop2Neighs(std::max(G.numU, G.numV));
    intV hop2NeighsPtr = 0;

    double decmpose_start = getWallTime();
    int numEdgesPeeled = 0;
    while (!queue.empty())
    {
        // numEdgesPeeled++;
        // assert(numEdgesPeeled <= G.numE);
        // std::cout << numEdgesPeeled << "\r";
        pair<intE, intE> kv = queue.top();

        intE e = kv.first;
        intE k = kv.second;
        queue.pop();
        isProcessed[e] = 1;

        if (k == 0)
            continue;

        // u -> vertex whose 2-hop neighborhood will be explored
        intV u = eIdToV[e].first;
        intV v = eIdToV[e].second;
        if (hop2Size[u] > hop2Size[v])
            std::swap(u, v);

        // Mark neighbors of v
        for (intV i = 0; i < G.deg[v]; i++)
        {
            intV neigh = G.adj[v][i];
            intE e3 = G.eId[v][i];
            if ((neigh == u) || (isProcessed[e3] == 1))
                continue;
            marked[neigh] = e3;
        }

        // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
        for (intV i = 0; i < G.deg[u]; i++)
        {
            intV neigh = G.adj[u][i];
            intE e1 = G.eId[u][i];
            intE e1Updates = 0;
            if ((neigh == v) || (isProcessed[e1] == 1))
                continue;
            // intV neighDeg;
            for (intV j = 0; j < G.deg[neigh]; j++)
            {
                intV neighOfNeigh = G.adj[neigh][j];
                intV e2 = G.eId[neigh][j];
                if ((isProcessed[e2] == 1) || (marked[neighOfNeigh] > G.numE))
                    continue;
                if (numW[neighOfNeigh] == 0)
                    hop2Neighs[hop2NeighsPtr++] = neighOfNeigh;
                numW[neighOfNeigh]++;
                tipVal[e2] = max(k, tipVal[e2] - 1);
                queue.update(e2, tipVal[e2]);
                ++e1Updates;
            }
            tipVal[e1] = max(k, tipVal[e1] - e1Updates);
            queue.update(e1, tipVal[e1]);
        }

        for (intV i = 0; i < hop2NeighsPtr; i++)
        {
            intE e3 = marked[hop2Neighs[i]];
            // assert(e3 < G.numE);
            tipVal[e3] = std::max(k, tipVal[e3] - numW[hop2Neighs[i]]);
            queue.update(e3, tipVal[e3]);
            numW[hop2Neighs[i]] = 0;
        }

        // Reset 2-hop neighborhood
        hop2NeighsPtr = 0;

        // Reset marked neighbors of v
        for (intV i = 0; i < G.deg[v]; i++)
            marked[G.adj[v][i]] = G.numE + 1;
        G.maxK = k;
    }
    double end = getWallTime();
    // cout << " sort = " << sort_end - start << " ,reorder = " << reorder_end - sort_end << ",label = " << label_end - reorder_end << ", count butterfly = " << count_butterfly_end - label_end << ", copy butterfly = " << copy_butterfly_end - count_butterfly_end << ", decompose = " << end - decmpose_start << ", total = " << end - start << endl;
    // cout << "total time = " << end - start << endl;
    return;
}

bool kb_decompose(BGraph &G, intB need_k)
{
    double start = getWallTime();
    vector<intV> &labelsToVertex(G.labelsToV);
    G.sort_deg(labelsToVertex);
    vector<intV> vertexToLabels;
    invertMap(labelsToVertex, vertexToLabels);
    double sort_end = getWallTime();
    // printVec(vertexToLabels);
    G.reorder_in_place(vertexToLabels);
    double reorder_end = getWallTime();
    // printVec(vertexToLabels);

    label_edges(G);
    double label_end = getWallTime();

    std::vector<intE> &butterflyCnt(G.butterflyCnt);
    vector<intV> wedgeCnt(G.numT, 0);
    count_per_edge(G, butterflyCnt, wedgeCnt);
    intB totCnt = vecAccuSum<intB, intE>(butterflyCnt) / 4;
    // cout << "total butterfly : " << totCnt << endl;
    double count_butterfly_end = getWallTime();
    std::vector<intE> &tipVal(G.bitrussVal);
    tipVal = butterflyCnt;
    double copy_butterfly_end = getWallTime();

    // edge ID to vertices (u,v)
    std::vector<std::pair<intV, intV>> &eIdToV(G.eIdToV);
    edgeId_to_vertices(G, eIdToV);

    // init priority queue
    KHeap<intE, intE> queue(G.numE);
    for (intV i = 0; i < G.numE; i++)
        queue.update(i, tipVal[i]);

    // reset wedge counts
    std::vector<intV> &numW = wedgeCnt;
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;

    // 2-hop neighborhood size. Used to select which vertex to start from
    std::vector<intE> hop2Size(G.numT, 0);
    for (intV i = 0; i < G.numT; i++)
        for (intV j = 0; j < G.deg[i]; j++)
            hop2Size[i] += G.deg[G.adj[i][j]];

    // has the edge been processed
    std::vector<bool> isProcessed(G.numE, 0);
    // is the vertex in the neighborhood of the edge being peeled
    std::vector<intE> marked(G.numT, G.numE + 1);

    // start peeling
    std::vector<intV> hop2Neighs(std::max(G.numU, G.numV));
    intV hop2NeighsPtr = 0;

    double decmpose_start = getWallTime();
    while (!queue.empty())
    {

        pair<intE, intE> kv = queue.top();

        intE e = kv.first;
        intE k = kv.second;
        queue.pop();
        if (k >= need_k)
        {
            return true;
        }
        isProcessed[e] = 1;

        if (k == 0)
            continue;

        // u -> vertex whose 2-hop neighborhood will be explored
        intV u = eIdToV[e].first;
        intV v = eIdToV[e].second;
        if (hop2Size[u] > hop2Size[v])
            std::swap(u, v);

        // Mark neighbors of v
        for (intV i = 0; i < G.deg[v]; i++)
        {
            intV neigh = G.adj[v][i];
            intE e3 = G.eId[v][i];
            if ((neigh == u) || (isProcessed[e3] == 1))
                continue;
            marked[neigh] = e3;
        }

        // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
        for (intV i = 0; i < G.deg[u]; i++)
        {
            intV neigh = G.adj[u][i];
            intE e1 = G.eId[u][i];
            intE e1Updates = 0;
            if ((neigh == v) || (isProcessed[e1] == 1))
                continue;
            // intV neighDeg;
            for (intV j = 0; j < G.deg[neigh]; j++)
            {
                intV neighOfNeigh = G.adj[neigh][j];
                intV e2 = G.eId[neigh][j];
                if ((isProcessed[e2] == 1) || (marked[neighOfNeigh] > G.numE))
                    continue;
                if (numW[neighOfNeigh] == 0)
                    hop2Neighs[hop2NeighsPtr++] = neighOfNeigh;
                numW[neighOfNeigh]++;
                tipVal[e2] = max(k, tipVal[e2] - 1);
                queue.update(e2, tipVal[e2]);
                ++e1Updates;
            }
            tipVal[e1] = max(k, tipVal[e1] - e1Updates);
            queue.update(e1, tipVal[e1]);
        }

        for (intV i = 0; i < hop2NeighsPtr; i++)
        {
            intE e3 = marked[hop2Neighs[i]];
            // assert(e3 < G.numE);
            tipVal[e3] = std::max(k, tipVal[e3] - numW[hop2Neighs[i]]);
            queue.update(e3, tipVal[e3]);
            numW[hop2Neighs[i]] = 0;
        }

        // Reset 2-hop neighborhood
        hop2NeighsPtr = 0;

        // Reset marked neighbors of v
        for (intV i = 0; i < G.deg[v]; i++)
            marked[G.adj[v][i]] = G.numE + 1;
        G.maxK = k;
    }
    // double end = getWallTime();
    // cout << " sort = " << sort_end - start << " ,reorder = " << reorder_end - sort_end << ",label = " << label_end - reorder_end << ", count butterfly = " << count_butterfly_end - label_end << ", copy butterfly = " << copy_butterfly_end - count_butterfly_end << ", decompose = " << end - decmpose_start << ", total = " << end - start << endl;
    // cout << "total time = " << end - start << endl;
    return false;
}
