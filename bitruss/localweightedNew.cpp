#include "time.hpp"
#include "weighted_bipartite_graph.hpp"
#include "utils.hpp"
#include "weighted_community.hpp"
#include "decompose.hpp"

double findbcc_time;
double time1_start;
double time1_end;
double time2_start;
double time2_end;
double time_ccb = 0;
double time_peel = 0;

int main(int argc, char const *argv[])
{

    // string datasetname = "filmtrust";
    // string datasetname = "movie100k";
    // string datasetname = "test";
    string datasetname = "github_w";
    // string datasetname = "fake";

    string inputfile = "../../dataset/" + datasetname + ".txt";
    string outputfile = "../../out/" + datasetname + "_res.txt";

    BGraph BG;
    BG.read_graph(inputfile);
    decompose(BG);
    BG.init_btmap();
    BG.init_weightmap();

    intB k = 46;
    int r = 2;
    if (k > BG.maxK)
    {
        cout << "k is illegal" << endl;
        return 0;
    }
    double st = getWallTime();
    top_r_bitruss_weighted_local2(BG, k, r);
    double ed = getWallTime();
    cout << "findbcc time cost = " << findbcc_time << " sec" << endl;
    cout << "time cost = " << ed - st << " sec" << endl;

    return 0;
}
