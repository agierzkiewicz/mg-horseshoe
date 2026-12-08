// check_positivity.cpp --- RIGOROUS: all functions in the boxes are positive.
//
// The Mackey--Glass nonlinearity x^n with n = 9.65 is defined only for x >= 0, and the equation is
// considered on the forward invariant cone of nonnegative functions. This program proves that every
// function in each box B (the whole box, z1 in [-w_B, w_B], with the same thickness eps in z0 and the same
// stable radii and tails as in phat_image) takes values in an interval [lo, hi] with lo > 0.
//
// In the (p,n)-representation a function on [-1, 0] is given by x(0) (index 0) and, on the grid interval
// starting at t_j = -j h (j = 1..p), by its Taylor jet c_{j,0..n} at t_j and a bound Xi_j of the coefficient
// of order n+1 on the interval:
//     x(t_j + d) in  sum_{q=0}^{n} c_{j,q} d^q + Xi_j d^{n+1},   d in [0, h].
// We evaluate this with interval arithmetic for d in [-h, h] (which also covers the opposite convention,
// at the price of a slight overestimate), for the interval enclosure of the coefficients over the whole box,
// v = x + C r0 + B r (the same expression as in phat_image.cpp).
//
// usage:  ./check_positivity [B1 B2 ...]      (default: all 14 boxes)
// Input (current directory): coords_B.bin (prepare_coords), w_B.txt, r_B.txt, Xi_B.txt.
// Output: one line per box on stdout and in positivity.txt; exit status 0 iff all boxes are positive.
//
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#include <iostream>
#include <capd/capdlib.h>
#include <capd/ddes/ddeslib.h>
#include <capd/ddeshelper/ddeshelperlib.h>
#include <capd/ddeshelper/DDEHelperRigorous.hpp>
#include "mgh.h"
using namespace std;
using capd::interval;
typedef capd::ddes::MackeyGlass<interval, interval> Eq;
typedef capd::ddeshelper::RigorousHelper<Eq, 1> IS;
typedef IS::Vector IVec;
typedef IS::Matrix IMat;
using namespace mgh;

int main(int argc, char** argv) {
  vector<string> boxes;
  for (int i = 1; i < argc; ++i) boxes.push_back(argv[i]);
  if (boxes.empty()) boxes = boxNames();

  IS::ParamsVector params{gammaParam(), betaParam(), nParam(), interval(1.)};
  IS setup(P, N, params, -REQ_DELAYS, 10 * P);
  if ((int)setup.M() != M) { cerr << "unexpected dimension " << setup.M() << endl; return 1; }
  const interval h = interval(1.0) / interval(P);            // exact (P is a power of 2)
  const interval d = interval(-1., 1.) * h;

  ofstream out("positivity.txt"); out.precision(17); cout.precision(10);
  bool all = true;
  for (auto& nm : boxes) {
    BoxCoords<IVec, IMat> b = loadBoxCoordsBin<IVec, IMat>(nm);
    IS::CoordinateSystem cs(b.x, b.s, b.c, capd::poincare::MinusPlus, b.C, b.Ci);
    double w = loadScalar("w_" + nm + ".txt");
    capd::DVector r = loadVec<capd::DVector>("r_" + nm + ".txt");
    capd::DVector xi = loadVec<capd::DVector>("Xi_" + nm + ".txt");
    IVec dx(M), r0(M), Xi(xi.dimension());
    for (int i = 2; i < M; ++i) r0[i] = interval(-r[i], r[i]);
    for (unsigned i = 0; i < xi.dimension(); ++i) Xi[i] = interval(-xi[i], xi[i]);
    r0[1] = interval(-w, w);
    {   // thickness in z0, exactly as in phat_image.cpp
      IVec sC = transpose(cs.coords) * cs.vsection;
      interval num = cs.secvalue - cs.vsection * cs.reference;
      for (int j = 1; j < M; ++j) num -= sC[j] * (dx[j] + r0[j]);
      double eps = capd::abs(num / sC[0]).rightBound();
      r0[0] = interval(-eps, eps);
    }
    IS::Solution X0 = setup.dataToSolution(cs, dx, r0, Xi);
    IVec v = X0.get_x() + X0.get_C() * X0.get_r0() + X0.get_B() * X0.get_r();
    IVec xiB = X0.get_Xi();
    if ((int)xiB.dimension() != P) { cerr << "unexpected tail dimension " << xiB.dimension() << endl; return 1; }

    interval range = v[0];
    for (int j = 1; j <= P; ++j) {
      int base = 1 + (j - 1) * (N + 1);
      interval val = xiB[j - 1];                              // Horner: ((Xi d + c_n) d + ... ) d + c_0
      for (int q = N; q >= 0; --q) val = val * d + v[base + q];
      range = intervalHull(range, val);
    }
    bool pos = range.leftBound() > 0.;
    all &= pos;
    cout << nm << ": values in [" << range.leftBound() << ", " << range.rightBound() << "] "
         << (pos ? "POSITIVE" : "NOT PROVEN") << endl;
    out << nm << " " << range.leftBound() << " " << range.rightBound() << " " << (pos ? "POSITIVE" : "NOT_PROVEN") << "\n";
  }
  cout << (all ? "ALL BOXES CONSIST OF POSITIVE FUNCTIONS" : "POSITIVITY NOT PROVEN") << endl;
  out << (all ? "ALL POSITIVE" : "NOT PROVEN") << "\n";
  return all ? 0 : 2;
}
