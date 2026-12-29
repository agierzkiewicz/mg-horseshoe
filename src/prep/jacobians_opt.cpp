// jacobians_opt.cpp --- derivatives DP-hat and vector fields along both loops for the time-optimal
// sections S_B = { sopt_B . x = sopt_B . xbar_B } (input to coords.py). Prints the defects |P(x) - xbar_dst|.
// Each source point is independent: ./prep_jacobians_opt chain0_0 [chain1_3 ...] (see prep/run_prep.sh).
// NON-RIGOROUS preparation step (documentation of how the data in data/boxes.tar.xz were obtained).
// Not needed to verify the proof: the rigorous programs only use the resulting data files, which
// DEFINE the sets; errors here can only make the rigorous verification fail, not make it wrong.
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#include <iostream>
#include <map>
#include <capd/capdlib.h>
#include <capd/ddes/ddeslib.h>
#include <capd/ddeshelper/ddeshelperlib.h>
#include <capd/ddeshelper/DDEHelperNonrigorous.hpp>
#include "../mgh.h"
using namespace mgh;
using namespace std;
typedef capd::ddes::MackeyGlass<double,double> Eq;
typedef capd::ddeshelper::NonrigorousHelper<Eq,1,capd::DMatrix,capd::DVector> DDEs;
typedef DDEs::Vector Vec; typedef DDEs::Matrix Mat;
int main(int argc, char** argv){   // optional arguments: source points (chain*_j) to process (default: all 15)
  DDEs::ParamsVector params{2.0, 4.0, 9.65, 1.0};
  DDEs setup(params, P, N, -REQ_DELAYS);
  int Mdim=setup.M();
  map<string,string> pt={{"X","X_center"}};
  for (int j=1;j<=6;++j) pt["A"+to_string(j)]="chain0_"+to_string(j);
  for (int j=1;j<=7;++j) pt["B"+to_string(j)]="chain1_"+to_string(j);
  vector<pair<string,string>> tr={{"chain0_0","A1"},{"chain1_0","B1"}};
  for (int j=1;j<=6;++j) tr.push_back({"chain0_"+to_string(j), j<6? "A"+to_string(j+1):"X"});
  for (int j=1;j<=7;++j) tr.push_back({"chain1_"+to_string(j), j<7? "B"+to_string(j+1):"X"});
  if (argc > 1){ vector<pair<string,string>> sel; for (auto& t: tr) for (int a=1;a<argc;++a) if (t.first==argv[a]) sel.push_back(t); tr=sel; }
  for (auto& t: tr){
    Vec x=loadVec<Vec>(t.first+".txt"); Vec xd=loadVec<Vec>(pt[t.second]+".txt"); Vec s=loadVec<Vec>("sopt_"+t.second+".txt");
    auto sec=setup.makeC1Section(s, s*xd);
    Vec Px(Mdim), fPx(Mdim); Mat V(Mdim,Mdim), DP(Mdim,Mdim); double tt;
    setup.poincare(sec, x, tt, Px, fPx, V, DP);
    double e=0; for(int i=0;i<Mdim;++i) e=max(e,fabs(Px[i]-xd[i]));
    saveMat("DPo_"+t.first+".txt", DP); saveVec("fPo_"+t.first+".txt", fPx);
    cout << t.first << " -> " << t.second << ": time " << tt << ", |P(x) - xbar_dst|_inf = " << e << endl;
  }
}
