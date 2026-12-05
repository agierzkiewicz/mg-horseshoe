// phat_image.cpp --- RIGOROUS part of the proof.
//
// Computes an enclosure of the image of a box (or of a piece / an edge of it) under the map
//     P-hat_{SRC -> DST} = first UPWARD crossing of the section S_DST after time (n+1)tau = 5 delays,
// expressed in the coordinates of the target box DST, and verifies that P-hat is well defined
// on the set (unique transversal upward crossing, no earlier upward crossing after time 5).
// The set is integrated once; the same pass checks the crossings step by step and, on the crossing
// step, encloses the crossing time and the image (see the comments in main()).
//
// usage:  ./phat_image SRC MODE [i m] -- DST1 [DST2 ...]
//   MODE = full | left | right | point | piece i m | disjoint
//     full    : whole box, z1 in [-w, w]
//     left    : edge z1 = -w,    right : edge z1 = +w
//     point   : the centre of the box only (no stable part, no tail)
//     piece   : the i-th of m equal pieces of [-w, w] in z1 (pieces cover [-w, w])
//     disjoint: rigorous check that the box DST1 is disjoint from SRC (z1-coordinate of DST1 in the
//               coordinates of SRC misses [-w_SRC, w_SRC]); writes disjoint_SRC_DST1.txt
// Input files in the current directory, for every box B involved:
//   coords_B.bin                             (box coordinates, section and rigorous C^{-1};
//                                             written once by prepare_coords from xbar_B, C2_B, s_B, c_B)
//   w_B.txt, r_B.txt, Xi_B.txt              (half-width in z1, stable radii, tail bounds; data/sizes)
// Output files:
//   img_SRC_TAG__DST.txt : M intervals (image in DST coordinates, z0 ... z640), then p intervals
//                          (tail of the image), then the interval of the return time T
//   chk_SRC_TAG__DST.txt : "OK ..." if P-hat is proven well defined on the set, "FAIL ..." otherwise
//
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#include <chrono>
#include <iostream>
#include <sstream>
#include <capd/capdlib.h>
#include <capd/ddes/ddeslib.h>
#include <capd/ddeshelper/ddeshelperlib.h>
#include <capd/ddeshelper/DDEHelperRigorous.hpp>
#include "mgh.h"
#include "fastmul.h"
using namespace std;
using capd::interval;
typedef capd::ddes::MackeyGlass<interval, interval> Eq;
typedef capd::ddeshelper::RigorousHelper<Eq, 1> IS;
typedef IS::Vector IVec;
typedef IS::Matrix IMat;
using namespace mgh;

static IS::CoordinateSystem coordinateSystem(const string& nm) {
  BoxCoords<IVec, IMat> b = loadBoxCoordsBin<IVec, IMat>(nm);
  return IS::CoordinateSystem(b.x, b.s, b.c, capd::poincare::MinusPlus, b.C, b.Ci);
}

int main(int argc, char** argv) {
  if (argc < 4) { cerr << "usage: " << argv[0] << " SRC MODE [i m] -- DST1 [DST2 ...]" << endl; return 1; }
  string src = argv[1], mode = argv[2]; int a = 3;
  int pi = 0, pm = 1;
  if (mode == "piece") { if (argc < 7) { cerr << "usage error" << endl; return 1; } pi = atoi(argv[3]); pm = atoi(argv[4]); a = 5; }
  if (a >= argc || string(argv[a]) != "--") { cerr << "usage error" << endl; return 1; }
  vector<string> dsts; for (int i = a + 1; i < argc; ++i) dsts.push_back(argv[i]);
  if (dsts.empty()) { cerr << "usage error: no target box" << endl; return 1; }

  // (gamma, beta, n, tau) of capd::ddes::MackeyGlass in the rescaled equation
  IS::ParamsVector params{gammaParam(), betaParam(), nParam(), interval(1.)};
  // -REQ_DELAYS: crossings are looked for only after REQ_DELAYS*p = (n+1)p steps (time (n+1)tau);
  // at most 10p steps (10 delays) are computed.
  IS setup(P, N, params, -REQ_DELAYS, 10 * P);
  if ((int)setup.M() != M) { cerr << "unexpected dimension " << setup.M() << endl; return 1; }
  const int idx = IDX_DELAYED;
  auto t0 = chrono::steady_clock::now();

  // ------------------------------------------------------------------ disjointness of two boxes
  if (mode == "disjoint") {
    IS::CoordinateSystem ca = coordinateSystem(src), cb = coordinateSystem(dsts[0]);
    double wa = loadScalar("w_" + src + ".txt"), wb = loadScalar("w_" + dsts[0] + ".txt");
    capd::DVector rb = loadVec<capd::DVector>("r_" + dsts[0] + ".txt");
    IVec z(M); for (int i = 2; i < M; ++i) z[i] = interval(-rb[i], rb[i]); z[1] = interval(-wb, wb);
    {
      IVec sC = transpose(cb.coords) * cb.vsection; interval num = cb.secvalue - cb.vsection * cb.reference;
      for (int j = 1; j < M; ++j) num -= sC[j] * z[j];
      double e = capd::abs(num / sC[0]).rightBound(); z[0] = interval(-e, e);
    }
    IVec za = ca.inverseCoords * ((cb.reference - ca.reference) + cb.coords * z);
    bool disj = (za[1] > wa) || (za[1] < -wa);
    cerr << "box " << dsts[0] << " in coordinates of " << src << ": u = " << za[1] << " vs w = " << wa
         << " -> " << (disj ? "DISJOINT" : "NOT PROVEN") << endl;
    ofstream("disjoint_" + src + "_" + dsts[0] + ".txt") << (disj ? "DISJOINT" : "NOT PROVEN") << " " << za[1] << "\n";
    return disj ? 0 : 2;
  }

  // ------------------------------------------------------------------ the source set
  IS::CoordinateSystem cin = coordinateSystem(src);
  double w = loadScalar("w_" + src + ".txt");
  capd::DVector r = loadVec<capd::DVector>("r_" + src + ".txt");
  capd::DVector xi = loadVec<capd::DVector>("Xi_" + src + ".txt");
  IVec dx(M), r0(M), Xi(xi.dimension());
  for (int i = 2; i < M; ++i) r0[i] = interval(-r[i], r[i]);
  for (unsigned i = 0; i < xi.dimension(); ++i) Xi[i] = interval(-xi[i], xi[i]);
  if (mode == "full") r0[1] = interval(-w, w);
  else if (mode == "left") dx[1] = -w;
  else if (mode == "right") dx[1] = w;
  else if (mode == "point") { r0 = IVec(M); Xi = IVec(xi.dimension()); }
  else if (mode == "piece") {
    // the i-th piece; the right end of piece i and the left end of piece i+1 are given by the same
    // expression, and the last piece ends exactly at w, so the pieces cover [-w, w]
    double lo = -w + 2.0 * w * pi / pm, hi = (pi == pm - 1) ? w : -w + 2.0 * w * (pi + 1) / pm;
    interval pc(lo, hi); dx[1] = interval(mid(pc)); r0[1] = pc - dx[1];
  } else { cerr << "unknown mode " << mode << endl; return 1; }
  {
    // the box lies in its section S_SRC; the thickness eps in the transversal coordinate z0
    // covers the part of the section over the given ranges of z1, ..., z640
    IVec sC = transpose(cin.coords) * cin.vsection;
    interval num = cin.secvalue - cin.vsection * cin.reference;
    for (int j = 1; j < M; ++j) num -= sC[j] * (dx[j] + r0[j]);
    double eps = capd::abs(num / sC[0]).rightBound();
    r0[0] = interval(-eps, eps);
  }
  string tag = mode; if (mode == "piece") tag += "_" + to_string(pi);

  // ------------------------------------------------------------------ images
  IS::Solution X0 = setup.dataToSolution(cin, dx, r0, Xi);
  const interval hstep = interval(1.0) / interval(P);   // exact (P is a power of 2)
  const double hh = hstep.rightBound();
  const interval gam = gammaParam(), bet = betaParam(), nn = nParam();
  for (auto& dn : dsts) {
    IS::CoordinateSystem cd = coordinateSystem(dn);
    IS::Section sec(setup.d(), setup.p(), setup.n(), cd.vsection, cd.secvalue);   // section of the TARGET box
    IS::Solver solver = setup.makeSolver();
    IS::Solution curve(X0);
    IS::Solution Y(X0); Y *= 0.;
    IS::Solution PX(X0); PX *= 0.;
    IS::Real T;
    const IVec sv = cd.vsection;

    // ---- P-hat = the first UPWARD (MinusPlus) crossing of the target section after time (n+1)tau ----
    // With s(x) = s.x - c, we go step by step over [t_k, t_k + h], k >= (n+1)p, using the grid values
    // s_k = s(x_{t_k}) and an enclosure dS of d/dt s(x_t) over the whole step (from the jets):
    //   d/dt s(x_t) = s_0 f(x(t), x(t-1)) + sum_j ( sum_{q<n} s_{j,q} (q+1) c_{j,q+1} + s_{j,n} (n+1) Xi_j ).
    // We require:
    //   - every step before the crossing step contains no upward crossing: s < 0 or s > 0 on the
    //     whole step, or exactly one transversal DOWNWARD crossing (s_k > 0 > s_{k+1}, dS < 0);
    //   - on the crossing step s_k < 0 < s_{k+1} and dS > 0 (s strictly increasing on the whole step,
    //     so every solution has exactly one, transversal, zero of s in the step).
    // On the crossing step we look for eps_a < eps_b in [0, h] such that the WHOLE set has s < 0 at
    // t_k + eps_a and s > 0 at t_k + eps_b (by monotonicity the crossing time of every solution then
    // lies in t_k + [eps_a, eps_b]), and the image is the enclosure of the segments x_t,
    // t in t_k + [eps_a, eps_b].  The crossing time is only needed to this accuracy: its uncertainty
    // smears the image along the vector field, i.e. mainly in the coordinate z0, which is not used.
    string chk = "FAIL unknown";
    bool found = false;
    {
      int req = (N + 1) * P;
      for (int k = 0; k < req; ++k) curve.move(solver);
      auto dSof = [&](IS::Solution const& Yc) {
        IVec v = Yc.get_x() + Yc.get_C() * Yc.get_r0() + Yc.get_B() * Yc.get_r();
        IVec xiY = Yc.get_Xi();
        interval u = v[0], wv = v[IDX_DELAYED];
        interval fx = -gam * u + bet * wv / (interval(1.) + exp(nn * log(wv)));
        interval dS = sv[0] * fx;
        for (int j = 1; j <= P; ++j) {
          int b = 1 + (j - 1) * (N + 1);
          for (int q = 0; q < N; ++q) dS += sv[b + q] * interval(q + 1) * v[b + q + 1];
          dS += sv[b + N] * interval(N + 1) * xiY[j - 1];
        }
        return dS;
      };
      interval sk = sec(curve);
      bool done = false; int k = req; int ndown = 0;
      for (; k < 20 * P && !done; ++k) {
        curve.move(solver);                                                 // curve now at t_{k+1}
        interval sk1 = sec(curve);
        Y *= 0.;
        curve.epsilonShift(solver, interval(0., hh), Y);                    // all segments x_t, t in [t_k, t_k + h]
        interval dS = dSof(Y);
        interval sbound = sk + interval(0., hh) * dS;                       // s on the whole step (mean value theorem)
        ostringstream os; os.precision(6);
        if (sk < 0. && sk1 > 0. && dS > 0.) {
          // ---- enclosure of the crossing time inside the step ----
          // (1) non-rigorous guess e0 of the crossing time of the centre of the set: linear interpolation, then
          //     simplified Newton steps on the midpoint of s(x_{t_k+e}) with the slope mid(dS);
          // (2) rigorous check: the whole set has s < 0 at t_k + ea and s > 0 at t_k + eb, where ea, eb are e0
          //     shifted by the spread of s over the set divided by the slope (widened if the check fails).
          int nshift = 0;
          double slope = dS.mid().leftBound();
          double e0 = hh * (-sk.mid().leftBound()) / (sk1.mid().leftBound() - sk.mid().leftBound());
          e0 = std::min(std::max(e0, 0.), hh);
          double sw_lo = 0., sw_up = 0.;                                     // s.mid - s.left and s.right - s.mid at the guess
          double eprev = 0., sprev = 0.; bool havePrev = false;
          for (int it = 0; it < 8; ++it) {
            Y *= 0.; curve.epsilonShift(solver, interval(e0), Y); ++nshift;
            interval s0 = sec(Y);
            double sm = s0.mid().leftBound();
            sw_lo = sm - s0.leftBound(); sw_up = s0.rightBound() - sm;
            if (havePrev && e0 != eprev) { double sl = (sm - sprev) / (e0 - eprev); if (sl > 0.) slope = sl; }   // local secant slope
            eprev = e0; sprev = sm; havePrev = true;
            double corr = -sm / slope;
            if (std::abs(corr) < 1e-4 * (sw_lo + sw_up) / slope + 1e-17) break;
            e0 = std::min(std::max(e0 + corr, 0.), hh);
          }
          // the crossing times of the set are (approximately) in e0 + [-sw_up, sw_lo] / slope
          // side = -1: find ea with s < 0 on the whole set; side = +1: eb with s > 0. Only a successful test
          // is ever used (it is what makes the result rigorous); the search just makes [ea, eb] tight.
          auto bracket = [&](int side, double del0) {
            auto ok = [&](double e) {
              if (side < 0 && e <= 0.) return true;                          // at t_k: s_k < 0 already known
              if (side > 0 && e >= hh) return true;                          // at t_{k+1}: s_{k+1} > 0 already known
              Y *= 0.; curve.epsilonShift(solver, interval(e), Y); ++nshift;
              interval sy = sec(Y);
              return side < 0 ? (sy < 0.) : (sy > 0.);
            };
            auto at = [&](double del) { double e = e0 + side * del; return std::min(std::max(e, 0.), hh); };
            double good = del0, bad = 0.;
            while (!ok(at(good))) { bad = good; good *= 1.05; }              // widen until the test succeeds
            if (bad == 0.) {                                                 // first guess succeeded: shrink a little
              bad = 0.9 * good;
              if (ok(at(bad))) { good = bad; bad = 0.; }
            }
            for (int it = 0; it < 5 && bad > 0.; ++it) {                     // a few bisection steps between bad and good
              double mid = 0.5 * (bad + good);
              if (ok(at(mid))) good = mid; else bad = mid;
            }
            return at(good);
          };
          double ea = bracket(-1, sw_up / slope);
          double eb = bracket(+1, sw_lo / slope);
          curve.epsilonShift(solver, interval(ea, eb), PX);
          T = interval(k) * hstep + interval(ea, eb);
          os << "OK step " << k << " s_k=" << sk.rightBound() << " s_k+1=" << sk1.leftBound() << " dS>=" << dS.leftBound()
             << " down=" << ndown << " eps=[" << ea << "," << eb << "] shifts=" << nshift;
          chk = os.str(); done = true; found = true; break;
        }
        bool neg = (sbound < 0.) || (dS > 0. && sk1 < 0.) || (dS < 0. && sk < 0.);
        bool pos = (sbound > 0.) || (dS > 0. && sk > 0.) || (dS < 0. && sk1 > 0.);
        bool down = (sk > 0. && sk1 < 0. && dS < 0.);
        if (down) ++ndown;
        if (!(neg || pos || down)) { os << "FAIL undecided step " << k << " s_k=" << sk << " s_k+1=" << sk1 << " dS=" << dS; chk = os.str(); done = true; break; }
        sk = sk1;
      }
      if (!done) chk = "FAIL no crossing found";
    }
    { ofstream oc("chk_" + src + "_" + tag + "__" + dn + ".txt"); oc << chk << "\n"; }
    cerr << "check " << src << " -> " << dn << ": " << chk << endl;
    if (!found) { cerr << "no image written for " << dn << endl; continue; }

    // ---- the image in the coordinates of the target box (uses the rigorous inverse cd.inverseCoords) ----
    // the same formula as RigorousHelper::toCoords, with the two 641x641 interval matrix products
    // computed by rigorousMul (fastmul.h):  Pdx = Ci (x - ref) + (Ci C) r0 + (Ci B) r
    IVec Pdx(M), Pr0(M), PXi;
    Pdx = (cd.inverseCoords * (PX.get_x() - cd.reference))
        + rigorousMul(cd.inverseCoords, PX.get_C()) * PX.get_r0()
        + rigorousMul(cd.inverseCoords, PX.get_B()) * PX.get_r();
    capd::vectalg::split(Pdx, Pr0);
    PXi = PX.get_Xi();
    if (getenv("MGH_COMPARE")) {                                       // test: compare with the library version
      IVec Ldx(M), Lr0(M), LXi; setup.toCoords(PX, cd, Ldx, Lr0, LXi);
      IVec a = Pdx + Pr0, b = Ldx + Lr0; double wr = 0.; bool contains = true;
      for (int i = 1; i < M; ++i) { double wa = a[i].rightBound() - a[i].leftBound(), wb = b[i].rightBound() - b[i].leftBound();
        wr = std::max(wr, wa / wb); if (!(a[i].leftBound() <= b[i].leftBound() && a[i].rightBound() >= b[i].rightBound())) contains = false; }
      double dev = 0.;                                                   // largest endpoint difference relative to the width
      for (int i = 1; i < M; ++i) { double w = b[i].rightBound() - b[i].leftBound();
        dev = std::max(dev, std::max(std::abs(a[i].leftBound() - b[i].leftBound()), std::abs(a[i].rightBound() - b[i].rightBound())) / w); }
      auto t0c = chrono::steady_clock::now(); IMat Pc = rigorousMul(cd.inverseCoords, PX.get_C());
      double tf = chrono::duration<double>(chrono::steady_clock::now() - t0c).count(); t0c = chrono::steady_clock::now();
      IMat Lc = cd.inverseCoords * PX.get_C(); double tl = chrono::duration<double>(chrono::steady_clock::now() - t0c).count();
      double mdev = 0.; for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) { double w = Lc[i][l].rightBound() - Lc[i][l].leftBound();
        if (w > 0) mdev = std::max(mdev, std::max(Pc[i][l].rightBound() - Lc[i][l].rightBound(), Lc[i][l].leftBound() - Pc[i][l].leftBound()) / w); }
      cerr << "COMPARE fast/library: max width ratio (j>=1) " << wr << ", fast contains library: " << contains
           << ", max |endpoint diff|/width " << dev << "; matrix Ci*C: fast " << tf << " s, library " << tl
           << " s, max excess of fast over library / width " << mdev << endl;
    }
    IVec img = Pdx + Pr0;
    ofstream o("img_" + src + "_" + tag + "__" + dn + ".txt"); o.precision(17);
    o << M << " " << PXi.dimension() << "\n";
    for (int i = 0; i < M; ++i) o << img[i].leftBound() << " " << img[i].rightBound() << "\n";
    for (unsigned i = 0; i < PXi.dimension(); ++i) o << PXi[i].leftBound() << " " << PXi[i].rightBound() << "\n";
    o << T.leftBound() << " " << T.rightBound() << "\n";
    cerr << src << " " << tag << " -> " << dn << ": u=" << img[1] << " sec=" << img[0] << " T=" << T << endl;
  }
  cerr << "time " << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << " s" << endl;
  return 0;
}
