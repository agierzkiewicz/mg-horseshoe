// disjoint.cpp --- RIGOROUS check that the 14 boxes of the horseshoe are pairwise disjoint (91 pairs).
//
// Box B = { xbar_B + C_B z : z0 in [-eps_B, eps_B], z1 in [-w_B, w_B], |z_j| <= r_{B,j} (j >= 2) },
// where eps_B is chosen so that the box contains the part of the section S_B over the given ranges.
// For a pair (a, b) we enclose box b in the coordinates of box a (with the rigorous enclosure of C_a^{-1});
// the boxes are disjoint if in some coordinate the enclosure misses the corresponding interval of box a.
// Both orders are tried. The cheap enclosure C_a^{-1}((xbar_b - xbar_a) + C_b [b]) is tried first; if it
// does not separate the boxes, C_a^{-1}(xbar_b - xbar_a) + (C_a^{-1} C_b)[b] is used (much less wrapping).
// Only the finite-dimensional parts are compared (disjoint finite-dimensional parts => disjoint sets).
//
// usage: ./disjoint > disjoint_all.txt
//   (in a directory with coords_*.bin written by prepare_coords and w_, r_ files of data/sizes)
//
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#include <iostream>
#include <map>
#include <sstream>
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
  vector<string> names = boxNames();
  map<string, Box> B;
  for (auto& nm : names) {
    Box bx; bx.b = loadBoxCoordsBin<IVec, IMat>(nm);
    double w = loadScalar("w_" + nm + ".txt"); capd::DVector r = loadVec<capd::DVector>("r_" + nm + ".txt");
    bx.rad = IVec(M);
    for (int i = 2; i < M; ++i) bx.rad[i] = interval(-r[i], r[i]);
    bx.rad[1] = interval(-w, w);
    double e = sectionThickness(bx.b, bx.rad); bx.rad[0] = interval(-e, e);
    B[nm] = bx;
    cerr << nm << " loaded (w = " << w << ", eps = " << e << ")" << endl;
  }
  int proven = 0, total = 0;
  for (size_t i = 0; i < names.size(); ++i)
    for (size_t k = i + 1; k < names.size(); ++k) {
      string res = "NOT PROVEN", how;
      for (int dir = 0; dir < 2 && res != "DISJOINT"; ++dir) {
        const string& na = dir ? names[k] : names[i];
        Box& a = B[na]; Box& b = B[dir ? names[i] : names[k]];
        IVec za = a.b.Ci * ((b.b.x - a.b.x) + b.b.C * b.rad);
        bool sep = false;
        for (int j = 0; j < M; ++j) if (za[j].leftBound() > a.rad[j].rightBound() || za[j].rightBound() < a.rad[j].leftBound()) sep = true;
        if (!sep) { IMat T = rigorousMul(a.b.Ci, b.b.C); za = a.b.Ci * (b.b.x - a.b.x) + T * b.rad; }
        for (int j = 0; j < M; ++j)
          if (za[j].leftBound() > a.rad[j].rightBound() || za[j].rightBound() < a.rad[j].leftBound()) {
            double gap = max(za[j].leftBound() - a.rad[j].rightBound(), a.rad[j].leftBound() - za[j].rightBound());
            double rel = gap / a.rad[j].rightBound();
            ostringstream o; o << "separated in coordinate " << j << " of " << na << ", gap/radius = " << setprecision(3) << rel;
            how = o.str(); res = "DISJOINT"; break;
          }
      }
      double dm = 0;
      for (int j = 0; j < M; ++j) dm = max(dm, capd::abs(B[names[i]].b.x[j] - B[names[k]].b.x[j]).rightBound());
      cout << names[i] << " " << names[k] << " " << res << " | distance of centres (sup, raw coefficients) " << setprecision(3) << dm << " | " << how << endl;
      ++total; if (res == "DISJOINT") ++proven;
    }
  cout << (proven == total ? "ALL " : "NOT ALL ") << total << " PAIRS DISJOINT (" << proven << " proven)" << endl;
  return proven == total ? 0 : 2;
}
