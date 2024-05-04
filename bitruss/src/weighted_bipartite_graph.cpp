#include "utils.hpp"
#include "weighted_bipartite_graph.hpp"
#include "time.hpp"
#include "global.hpp"
#include "decompose.hpp"
#include "weighted_community.hpp"
#include "kheap.hpp"

void BGraph::read_graph(std::string &filename)
{
    ifstream ifs(filename);
    if (!ifs.good())
    {
        cerr << "read_graph ifs broken" << endl;
        exit(1);
    }
    string line;
    vector<Edge> edges;
    vector<double> weightVec;
    intV u, v;
    double w;
    while (getline(ifs, line))
    {
        if (line[0] == '%')
            continue;
        stringstream ss(line);
        ss >> u >> v >> w;
        numU = max(u + 1, numU);
        numV = max(v + 1, numV);
        edges.push_back(make_pair(u, v));
        weightVec.push_back(w);
    }
    ifs.close();
    printf("%d edges read\n", edges.size());
    numT = numU + numV;
    numE = edges.size();
    cout << "numT = " << numT << endl;
    cout << "numU = " << numU << endl;
    cout << "numV = " << numV << endl;
    uLabels.resize(numU);
    for (intV i = 0; i < numU; i++)
        uLabels[i] = i;

    // in Koblenz format, both U and V indices start from 1
    // to distinguish, add numU to V indices
    vLabels.resize(numV);
    for (intV i = 0; i < numV; i++)
        vLabels[i] = i + numU;

    adj.resize(numT);
    intE numEdgesRead = edges.size();
    for (intE i = 0; i < numEdgesRead; i++)
    {
        u = edges[i].first;
        v = edges[i].second + numU;
        w = weightVec[i];
        adj[u].emplace_back(v);
        adj[v].emplace_back(u);
        weightMap[make_pair(u, v)] = w;
    }

    printf("adjacency list created\n");
    deleted.resize(numT, false);
    butterflyCnt.resize(numE);
    compute_deg();
}

void BGraph::read_graph_gen_weight(std::string &filename)
{
    ifstream ifs(filename);
    if (!ifs.good())
    {
        cerr << "read_graph ifs broken" << endl;
        exit(1);
    }
    string line;
    vector<Edge> edges;
    vector<double> weightVec;
    intV u, v;
    double w;
    RandomNumberGenerator rgen;
    while (getline(ifs, line))
    {
        if (line[0] == '%')
            continue;
        stringstream ss(line);
        ss >> u >> v;
        numU = max(u + 1, numU);
        numV = max(v + 1, numV);
        edges.push_back(make_pair(u, v));
        w = rgen.generate(1, 12);
        weightVec.push_back(w);
    }
    ifs.close();
    printf("%d edges read\n", edges.size());
    numT = numU + numV;
    numE = edges.size();
    cout << "numT = " << numT << endl;
    cout << "numU = " << numU << endl;
    cout << "numV = " << numV << endl;
    uLabels.resize(numU);
    for (intV i = 0; i < numU; i++)
        uLabels[i] = i;

    // in Koblenz format, both U and V indices start from 1
    // to distinguish, add numU to V indices
    vLabels.resize(numV);
    for (intV i = 0; i < numV; i++)
        vLabels[i] = i + numU;

    adj.resize(numT);
    intE numEdgesRead = edges.size();
    for (intE i = 0; i < numEdgesRead; i++)
    {
        u = edges[i].first;
        v = edges[i].second + numU;
        w = weightVec[i];
        adj[u].emplace_back(v);
        adj[v].emplace_back(u);
        weightMap[make_pair(u, v)] = w;
    }

    printf("adjacency list created\n");
    deleted.resize(numT, false);
    butterflyCnt.resize(numE);
    compute_deg();
}

void BGraph::init_btmap()
{
    btMap.resize(maxK + 1);
    for (intE e = 0; e < bitrussVal.size(); e++)
    {
        btMap[bitrussVal[e]].emplace_back(e);
    }
}

void BGraph::build_by_edge(vector<pair<Edge, pair<double, intB>>> &tempEdge)
{
    unordered_set<intV> uset;
    unordered_set<intV> vset;
    for (auto &[e, wb] : tempEdge)
    {
        uset.insert(e.first);
        vset.insert(e.second);
        numU = max(numU, e.first + 1);
        numV = max(numV, e.second + 1);
    }
    numT = numU + numV;
    realnumU = uset.size();
    realnumV = vset.size();
    numE = tempEdge.size();
    uLabels.resize(numU);
    for (intV i = 0; i < numU; i++)
        uLabels[i] = i;

    // in Koblenz format, both U and V indices start from 1
    // to distinguish, add numU to V indices
    vLabels.resize(numV);
    for (intV i = 0; i < numV; i++)
        vLabels[i] = i + numU;

    adj.resize(numT);
    intV u, v;
    for (auto &[e, wb] : tempEdge)
    {
        u = e.first;
        v = e.second + numU;
        adj[u].emplace_back(v);
        adj[v].emplace_back(u);
        weightMap[make_pair(u, v)] = wb.first;
        bitrussMap[make_pair(u, v)] = wb.second;
    }
    deleted.resize(numT, false);
    butterflyCnt.resize(numE);
    compute_deg();
}

void BGraph::build_by_edge2(vector<Edge> &tempEdge)
{
    unordered_set<intV> uset;
    unordered_set<intV> vset;
    for (auto &e : tempEdge)
    {
        uset.insert(e.first);
        vset.insert(e.second);
        numU = max(numU, e.first + 1);
        numV = max(numV, e.second + 1);
    }
    numT = numU + numV;
    realnumU = uset.size();
    realnumV = vset.size();
    numE = tempEdge.size();
    uLabels.resize(numU);
    for (intV i = 0; i < numU; i++)
        uLabels[i] = i;

    // in Koblenz format, both U and V indices start from 1
    // to distinguish, add numU to V indices
    vLabels.resize(numV);
    for (intV i = 0; i < numV; i++)
        vLabels[i] = i + numU;

    adj.resize(numT);
    intV u, v;
    for (auto &e : tempEdge)
    {
        u = e.first;
        v = e.second + numU;
        adj[u].emplace_back(v);
        adj[v].emplace_back(u);
    }
    deleted.resize(numT, false);
    butterflyCnt.resize(numE);
    compute_deg();
}

intE BGraph::k_bitruss_new(vector<int> &isDeleted, intB need_k)
{

    vector<intV> wedgeCnt(numT, 0);
    count_per_edge3(*this, this->butterflyCnt, wedgeCnt, isDeleted);
    // intB totCnt = vecAccuSum<intB, intE>(butterflyCnt) / 4;
    // cout << "total butterfly : " << totCnt << endl;
    std::vector<intE> &tipVal(this->butterflyCnt);

    // init priority queue
    KHeap<intE, intE> queue(numE);
    for (intV i = 0; i < numE; i++)
    {
        if (isDeleted[i] == 2)
            continue;
        queue.update(i, tipVal[i]);
    }

    // reset wedge counts
    std::vector<intV> &numW = wedgeCnt;
    for (intV i = 0; i < numW.size(); i++)
        numW[i] = 0;

    // 2-hop neighborhood size. Used to select which vertex to start from
    std::vector<intE> hop2Size(numT, 0);
    for (intV i = 0; i < numT; i++)
        for (intV j = 0; j < deg[i]; j++)
            hop2Size[i] += deg[adj[i][j]];

    // has the edge been processed
    // is the vertex in the neighborhood of the edge being peeled
    std::vector<intE> marked(numT, numE + 1);

    // start peeling
    std::vector<intV> hop2Neighs(max(numU, numV));
    intV hop2NeighsPtr = 0;
    int numPeel = 0;
    while (!queue.empty())
    {
        pair<intE, intE> kv = queue.top();

        intE e = kv.first;
        intE k = kv.second;
        queue.pop();
        if (k >= need_k)
        {
            return numPeel;
        }
        isDeleted[e] = 2;
        numPeel++;
        // cout << numPeel << endl;
        if (k == 0)
            continue;
        // u -> vertex whose 2-hop neighborhood will be explored
        intV u = eIdToV[e].first;
        intV v = eIdToV[e].second;
        if (hop2Size[u] > hop2Size[v])
            std::swap(u, v);

        // Mark neighbors of v
        for (intV i = 0; i < deg[v]; i++)
        {
            intV neigh = adj[v][i];
            intE e3 = eId[v][i];
            if ((neigh == u) || (isDeleted[e3] == 2))
                continue;
            marked[neigh] = e3;
        }

        // Explore 2-hop neighborhood and count #2-hop paths to 2-hop neighbors
        for (intV i = 0; i < deg[u]; i++)
        {
            intV neigh = adj[u][i];
            intE e1 = eId[u][i];
            intE e1Updates = 0;
            if ((neigh == v) || (isDeleted[e1] == 2))
                continue;
            // intV neighDeg;
            for (intV j = 0; j < deg[neigh]; j++)
            {
                intV neighOfNeigh = adj[neigh][j];
                intV e2 = eId[neigh][j];
                if ((isDeleted[e2] == 2) || (marked[neighOfNeigh] > numE))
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
        for (intV i = 0; i < deg[v]; i++)
            marked[adj[v][i]] = numE + 1;
        maxK = k;
    }
    return numPeel;
}

void BGraph::k_bitruss_compute(intB k, vector<intE> &edgeV, BGraph &ktG, bool unionBF)
{
    vector<pair<Edge, pair<double, intB>>> tempEdge;
    for (intE e : edgeV)
    {
        Edge edge = eIdtoEdge(e, labelsToV); // edge =  (u,v)
        pair<double, intB> pb = {wtMap[e], bitrussVal[e]};
        edge.second -= numU;
        tempEdge.push_back(make_pair(edge, pb));
    }
    ktG.build_by_edge(tempEdge);
    if (unionBF)
        shrink_unionbf(ktG);
    else
        shrink(ktG);
}

void BGraph::init_weightmap()
{
    wtMap.resize(numE);
    for (intE eid = 0; eid < bitrussVal.size(); eid++)
    {
        auto edge = eIdtoEdge(eid, labelsToV);
        wtMap[eid] = weightMap[edge];
    }
}

Edge BGraph::eIdtoEdge(intE eid, vector<intV> &labelsToVertex)
{
    intV nodei = labelsToVertex[eIdToV[eid].first];
    intV nodej = labelsToVertex[eIdToV[eid].second];
    intV uid, vid;
    if (nodei > nodej)
    {
        uid = nodej;
        vid = nodei;
    }
    else
    {
        vid = nodej;
        uid = nodei;
    }
    return make_pair(uid, vid);
}

void BGraph::sort_weight_descending(std::vector<intV> &sortedLabels)
{
    sortKV<intV, double>(sortedLabels, wtMap);
    // for (intV i = 0; i < numT; i++)
    //     std::cout << sortedLabels[i] << " ";
    // std::cout << "\n";
    return;
}

void BGraph::sort_weight_new(std::vector<intV> &sortedLabels)
{
    sortKV_Increasing<intV, double>(sortedLabels, wtMap);
    // for (intV i = 0; i < numT; i++)
    //     std::cout << sortedLabels[i] << " ";
    // std::cout << "\n";
    return;
}

void BGraph::sort_deg(std::vector<intV> &sortedLabels)
{
    sortedLabels.resize(numT);
    for (intV i = 0; i < numT; i++)
        sortedLabels[i] = i;
    sortKV<intV, intV>(sortedLabels, deg);
    // for (intV i = 0; i < numT; i++)
    //     std::cout << sortedLabels[i] << " ";
    // std::cout << "\n";
}

void BGraph::sort_adj(std::vector<intV> &priority)
{
    for (intV i = 0; i < numT; i++)
        sortKV(adj[i], priority);
}

void BGraph::reorder_in_place(std::vector<intV> &newLabels)
{
    std::vector<std::vector<intV>> adjNew(numT);
    std::vector<intV> uNew(numU);
    std::vector<intV> vNew(numV);
    std::vector<intV> degNew(numT);
    std::vector<intV> delNew(numT);
    for (intV i = 0; i < numU; i++)
        uNew[i] = newLabels[uLabels[i]];
    for (intV i = 0; i < numV; i++)
        vNew[i] = newLabels[vLabels[i]];
    sortIndices(uNew, std::less<intV>());
    sortIndices(vNew, std::less<intV>());
    for (intV i = 0; i < numT; i++)
    {
        intV numNeigh = adj[i].size();
        //        adjNew[newLabels[i]].resize(numNeigh);
        adjNew[newLabels[i]].swap(adj[i]);
        for (intV j = 0; j < numNeigh; j++)
            adjNew[newLabels[i]][j] = newLabels[adjNew[newLabels[i]][j]];
        //            adjNew[newLabels[i]][j] = newLabels[adj[i][j]];
        degNew[newLabels[i]] = deg[i];
        delNew[newLabels[i]] = deleted[i];
    }
    uNew.swap(uLabels);
    vNew.swap(vLabels);
    adjNew.swap(adj);
    degNew.swap(deg);
    delNew.swap(deleted);
    sort_adj();
}

void BGraph::sort_adj()
{
    for (intV i = 0; i < numT; i++)
        std::stable_sort(adj[i].begin(), adj[i].end());
}

void BGraph::compute_deg()
{
    deg.resize(numT, 0);
    // for U Node
    for (intV i = 1; i < numT; i++)
    {
        // set degree
        deg[i] = adj[i].size();
    }
}
void BGraph::init_unionButterflty()
{
    this->butterflyUnion = new DisjSetforEdge(numE);
    return;
}
void BGraph::destroy_unionButterflty()
{
    this->butterflyUnion->parent.clear();
    this->butterflyUnion->rank.clear();
    delete this->butterflyUnion;
    return;
}