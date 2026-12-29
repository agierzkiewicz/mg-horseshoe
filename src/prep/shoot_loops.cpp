// shoot_loops.cpp --- two return loops to the box X on the section S* = {3x(0) - x(-1) = 1.8}
// (rescaled equation, delay 1), Mackey--Glass with n = 9.65. Secant/Newton iteration along the unstable
// direction ua at the centre xa of X for loops of 7 and 8 steps of P-hat (P-hat = first crossing of S*
// after 5 delays = P^2). Input: xa.txt, ua.txt (initial guesses from the Python model of the attractor, written by
// scripts/prep/make_initial_guess.py; t0 below are the offsets of the two loops found in that model, cf. find_loops.py).
// Output: X_center.txt, X_tangent.txt, chain0_j.txt (loop A, j=0..7), chain1_j.txt (loop B, j=0..8).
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
int main(int argc, char** argv){
  DDEs::ParamsVector params{2.0, 4.0, 9.65, 1.0};
  DDEs setup(params, P, N, -REQ_DELAYS);
  int Mdim = setup.M(); int idx = IDX_DELAYED;
  Vec s(Mdim); s[0]=3.; s[idx]=-1.; double c=1.8;
  auto sec = setup.makeSection(s, c);
  Vec xa = loadVec<Vec>("xa.txt"), ua = loadVec<Vec>("ua.txt");
  auto onsec=[&](Vec x){ x[0]=(c + x[idx])/3.; return x; };
  auto Phat=[&](Vec x, int m){ Vec y(Mdim); for(int i=0;i<m;++i){ double t; setup.poincare(sec, x, t, y); x=y; } return x; };
  vector<int> loops = {7, 8};                     // P-hat steps (=14, 16 P-steps)
  vector<double> t0 = {1.78e-5, -3.26e-5};        // initial guesses from Python (sigma - x0)
  vector<double> tstar(2); vector<double> dg0 = {12207.5, 50903.6};
  double target=0.0;
  for (int pass=0; pass<5; ++pass){
    xa = onsec(xa); double uu = ua*ua;
    auto g=[&](double t, int m){ Vec y = Phat(onsec(xa + ua*t), m); return (ua*(y-xa))/uu - target; };
    for (int L=0; L<2; ++L){
      int m=loops[L];
      if (L==1 && pass>0){ t0[1]=tstar[0]-5.0436e-5; dg0[1]=50900.; }
      if (pass==2 && L==1) {} 
      double t=t0[L], der=dg0[L], gv=g(t,m);
      for (int it=0; it<30 && fabs(gv)>1e-12; ++it){
        double tn=t-gv/der; double gn=g(tn,m);
        if (fabs(gn)>fabs(gv)){ tn=t-0.3*gv/der; gn=g(tn,m); }
        if (fabs(tn-t)>1e-14) der=(gn-gv)/(tn-t);
        t=tn; gv=gn;
      }
      tstar[L]=t; double h=1e-10; double dd=(g(t+h,m)-g(t-h,m))/(2*h); dg0[L]=dd;
      cout << "pass " << pass << " loop " << m << ": t* = " << t << "  dg/dt = " << dd << "  g = " << gv << endl;
      t0[L]=tstar[L];
    }
    if (pass==2){ target=0.5*(tstar[0]+tstar[1]); for(int L=0;L<2;++L){ Vec dummy; } t0[0]=tstar[0]+target/dg0[0]; }
    if (pass==3){ target=0.0; }
    if (pass<4){
      // recentre X at the return point of loop 0 and update tangent by propagating ua along that loop
      double dlt=1e-8;
      Vec y0 = Phat(onsec(xa + ua*tstar[0]), loops[0]);
      Vec yp = Phat(onsec(xa + ua*(tstar[0]+dlt)), loops[0]), ym = Phat(onsec(xa + ua*(tstar[0]-dlt)), loops[0]);
      Vec un = (yp-ym)/(2*dlt); un *= sqrt(uu/(un*un)); if (un*ua<0) un=-un;
      double shift = (ua*(y0-xa))/uu;
      cout << "  recentre: |y0 - xa|_inf = " << [&]{double e=0; for(int i=0;i<Mdim;++i) e=max(e,fabs(y0[i]-xa[i])); return e;}() << ", along-u shift " << shift << endl;
      xa = y0; ua = un;
      for (int L=0;L<2;++L) t0[L] -= shift;  // keep the same physical points
    }
  }
  saveVec("X_center.txt", xa); saveVec("X_tangent.txt", ua);
  // chains
  for (int L=0; L<2; ++L){
    Vec x = onsec(xa + ua*tstar[L]);
    for (int j=0;j<=loops[L];++j){
      saveVec("chain"+to_string(L)+"_"+to_string(j)+".txt", x);
      if (j<loops[L]) x = Phat(x,1);
    }
    cout << "loop " << L << ": return offset from X centre (inf) = " << [&]{double e=0; for(int i=0;i<Mdim;++i) e=max(e,fabs(x[i]-xa[i])); return e;}() << endl;
  }
  return 0;
}
