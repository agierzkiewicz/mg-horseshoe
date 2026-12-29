// jacobians.cpp --- monodromies V, derivatives DP-hat and vector fields at the centre of X and along both
// loops, for the common section S* (input to sections.py). Each point is independent, so they can be processed
// in parallel: ./prep_jacobians NAME [NAME ...] (see prep/run_prep.sh).
// NON-RIGOROUS preparation step (documentation of how the data in data/boxes.tar.xz were obtained).
// Not needed to verify the proof: the rigorous programs only use the resulting data files, which
// DEFINE the sets; errors here can only make the rigorous verification fail, not make it wrong.
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#include <iostream>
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
int main(int argc, char** argv){   // optional arguments: names of the points to process (default: all 16)
  DDEs::ParamsVector params{2.0, 4.0, 9.65, 1.0};
  DDEs setup(params, P, N, -REQ_DELAYS);
  int Mdim=setup.M(); int idx=IDX_DELAYED;
  Vec s(Mdim); s[0]=3.; s[idx]=-1.; double c=1.8;
  auto sec=setup.makeC1Section(s,c);
  vector<string> names={"X_center"};
  for (int j=1;j<=6;++j) names.push_back("chain0_"+to_string(j));
  for (int j=1;j<=7;++j) names.push_back("chain1_"+to_string(j));
  names.push_back("chain0_0"); names.push_back("chain1_0");
  if (argc > 1) names.assign(argv + 1, argv + argc);
  for (auto& nm: names){
    Vec x=loadVec<Vec>(nm+".txt"); Vec Px(Mdim), fPx(Mdim); Mat V(Mdim,Mdim), DP(Mdim,Mdim); double t;
    setup.poincare(sec, x, t, Px, fPx, V, DP);
    saveMat("DP_"+nm+".txt", DP); saveMat("V_"+nm+".txt", V); saveVec("Px_"+nm+".txt", Px); saveVec("fP_"+nm+".txt", fPx);
    cout << nm << ": time " << t << endl;
  }
}
