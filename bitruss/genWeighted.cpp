#include "utils.hpp"

double time1_start;
double time1_end;
double time2_start;
double time2_end;
double time_ccb = 0;
double time_peel = 0;

int main(int argc, char const *argv[])
{

    string datasetname = "github";
    // string datasetname = "test";
    // string datasetname = "fake";

    string inputfile = "../../dataset/" + datasetname + ".txt";
    string outputfile = "../../dataset/" + datasetname + "_w.txt";

    ifstream ifs(inputfile);
    ofstream ofs(outputfile);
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
        w = rgen.generate(1, 12);
        ss >> u >> v;
        ofs << u << "\t" << v << "\t" << w << "\n";
    }
    ifs.close();
    ofs.close();
    cout << "weighted..." << endl;
    return 0;
}
