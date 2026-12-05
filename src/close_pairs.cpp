// close_pairs.cpp --- details for the pairs of boxes which lie close to each other
// (A_k, B_k), k = 1, 2, 3, and (A_k, B_{k+1}), k = 4, 5, 6: box B written in the coordinates of box A
// (rigorous enclosure), the number of separating coordinates and the best gap/radius ratio.
// Not needed for the proof (disjoint.cpp already proves disjointness); used for Table 3 of the paper.
//
// usage: ./close_pairs > close_pairs.txt   (same input files as disjoint.cpp: coords_*.bin, w_, r_)
//
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#include <iostream>
#include <map>
#include <capd/capdlib.h>
#include "mgh.h"
#include "fastmul.h"
using namespace std;
using capd::interval;
typedef capd::IVector IVec;
typedef capd::IMatrix IMat;
using namespace mgh;

struct Box { BoxCoords<IVec, IMat> b; IVec rad; };

int main() {
  map<string, Box> B;
  vector<pair<string, string>> prs = {{"A1", "B1"}, {"A2", "B2"}, {"A3", "B3"}, {"A4", "B5"}, {"A5", "B6"}, {"A6", "B7"}};
  for (auto& pr : prs)
    for (auto& nm : {pr.first, pr.second}) {
      if (B.count(nm)) continue;
      Box bx; bx.b = loadBoxCoordsBin<IVec, IMat>(nm);
      double w = loadScalar("w_" + nm + ".txt"); capd::DVector r = loadVec<capd::DVector>("r_" + nm + ".txt");
      bx.rad = IVec(M);
      for (int i = 2; i < M; ++i) bx.rad[i] = interval(-r[i], r[i]);
      bx.rad[1] = interval(-w, w);
      double e = sectionThickness(bx.b, bx.rad); bx.rad[0] = interval(-e, e);
      B[nm] = bx;
    }
  cout << setprecision(6);
  for (auto& pr : prs) {
    Box& a = B[pr.first]; Box& b = B[pr.second];
    IVec zc = a.b.Ci * (b.b.x - a.b.x);           // centre of b in coordinates of a
    IMat T = rigorousMul(a.b.Ci, b.b.C);
    IVec za = zc + T * b.rad;                      // the whole box b in coordinates of a
    double mx = 0; int jm = 0;
    for (int j = 2; j < M; ++j) { double v = capd::abs(za[j]).rightBound() / a.rad[j].rightBound(); if (v > mx) { mx = v; jm = j; } }
    double mxc = 0;
    for (int j = 2; j < M; ++j) mxc = max(mxc, capd::abs(zc[j]).rightBound() / a.rad[j].rightBound());
    int ns = 0; double best = 0; int jb = -1;
    for (int j = 1; j < M; ++j) {
      double g = max(za[j].leftBound() - a.rad[j].rightBound(), a.rad[j].leftBound() - za[j].rightBound());
      if (g > 0) { ++ns; if (g / a.rad[j].rightBound() > best) { best = g / a.rad[j].rightBound(); jb = j; } }
    }
    cout << pr.second << " in coordinates of " << pr.first << ":\n"
         << "  z0 = " << za[0] << " (eps = " << a.rad[0].rightBound() << ")\n"
         << "  z1 = " << za[1] << " (w = " << a.rad[1].rightBound() << "), z1 of the centre = " << zc[1] << "\n"
         << "  max_j>=2 |z_j|/r_j = " << mx << " (j = " << jm << "), for the centre: " << mxc << "\n"
         << "  separating coordinates j >= 1: " << ns << ", best j = " << jb << ", gap/radius = " << best << "\n";
  }
  return 0;
}
