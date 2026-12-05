// mgh.h --- common definitions for the computer-assisted proof of a topological horseshoe
//           in the Mackey--Glass equation (beta = 2, gamma = 1, tau = 2, n = 9.65).
//
// The equation is used in the rescaled form (time t -> t/tau, delay 1):
//     y'(t) = -2 y(t) + 4 y(t-1) / (1 + y(t-1)^n),    n = 9.65,
// i.e. capd::ddes::MackeyGlass with parameters (gamma, beta, n, tau) = (2, 4, 9.65, 1).
//
// Phase space: the (p,n)-representation of capdDDEs with p = 128, n = 4 (jets of order 4 on
// 128 grid intervals of length h = 1/128), so the finite-dimensional part lives in R^M,
// M = 1 + p(n+1) = 641. Index 0 is x(t); the coefficient c_{j,q} (j = 1..p, q = 0..n) has
// index 1 + (j-1)(n+1) + q; in particular x(t-1) = c_{p,0} has index IDX_DELAYED.
//
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#pragma once
#include <cfenv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
#include <capd/capdlib.h>

namespace mgh {

const int P = 128;                       // grid points per delay
const int N = 4;                         // order of jets
const int M = 1 + P * (N + 1);           // dimension of the finite-dimensional part (641)
const int IDX_DELAYED = 1 + (P - 1) * (N + 1);   // index of x(t-1) in the representation
const int REQ_DELAYS = N + 1;            // P-hat: first crossing after time (n+1)*tau = 5 delays

// parameters of the rescaled equation (exact intervals)
inline capd::interval gammaParam() { return capd::interval(2.); }
inline capd::interval betaParam()  { return capd::interval(4.); }
inline capd::interval nParam()     { return capd::interval(965.) / capd::interval(100.); }   // n = 9.65 (rigorous enclosure)

// the 14 boxes of the horseshoe and the graph of covering relations
//     X => A1 => A2 => ... => A6 => X,      X => B1 => B2 => ... => B7 => X
inline std::vector<std::string> boxNames() {
  return {"X", "A1", "A2", "A3", "A4", "A5", "A6", "B1", "B2", "B3", "B4", "B5", "B6", "B7"};
}

// ---------------------------------------------------------------------------------------------
// plain text I/O (vectors: dimension, then entries; matrices: rows cols, then entries row by row)
// ---------------------------------------------------------------------------------------------
template <class V> void saveVec(const std::string& f, const V& v) {
  std::ofstream o(f); o << std::setprecision(17) << v.dimension() << "\n";
  for (unsigned i = 0; i < v.dimension(); ++i) o << v[i] << "\n";
}
template <class V> V loadVec(const std::string& f) {
  std::ifstream in(f); int d = -1; in >> d;
  if (!in || d < 0 || d > 100000) throw std::runtime_error("cannot read vector file '" + f + "' (missing or corrupted)");
  V v(d); for (int i = 0; i < d; ++i) { double a; in >> a; v[i] = a; }
  return v;
}
template <class Mt> void saveMat(const std::string& f, const Mt& A) {
  std::ofstream o(f); o << std::setprecision(17) << A.numberOfRows() << " " << A.numberOfColumns() << "\n";
  for (unsigned i = 0; i < A.numberOfRows(); ++i) { for (unsigned j = 0; j < A.numberOfColumns(); ++j) o << A[i][j] << " "; o << "\n"; }
}
template <class Mt> Mt loadMat(const std::string& f) {
  std::ifstream in(f); int r = -1, c = -1; in >> r >> c;
  if (!in || r < 0 || c < 0 || r > 100000 || c > 100000) throw std::runtime_error("cannot read matrix file '" + f + "' (missing or corrupted)");
  Mt A(r, c); for (int i = 0; i < r; ++i) for (int j = 0; j < c; ++j) { double a; in >> a; A[i][j] = a; }
  return A;
}
inline double loadScalar(const std::string& f) { return loadVec<capd::DVector>(f)[0]; }

// scaling D = diag(h^q), q = order of the coefficient (D[0] = 1); all entries are exact powers of 2
inline std::vector<double> scaling() {
  std::vector<double> D(M); D[0] = 1.;
  for (int j = 0; j < P; ++j) for (int q = 0; q <= N; ++q) D[1 + j * (N + 1) + q] = std::pow(1.0 / P, q);
  return D;
}

// ---------------------------------------------------------------------------------------------
// Coordinates of a box.  The data files (non-rigorous, but they only DEFINE the sets) are
//   xbar_<B>.txt  centre,   C2_<B>.txt  coordinate matrix in the scaled space,
//   s_<B>.txt, c_<B>.txt   the section S_B = { x : s.x = c }.
// The box is { xbar + C z } with C = D^{-1} C2.  The inverse is enclosed rigorously:
//   R = numerical inverse of C2, E = I - R C2 computed in interval arithmetic, q = ||E||_inf;
//   if q < 1 then C2^{-1} in R + [-delta, delta] entrywise, delta = ||R||_inf q / (1 - q)
//   (Neumann series), and C^{-1} = C2^{-1} D.
// ---------------------------------------------------------------------------------------------
template <class IVec, class IMat>
struct BoxCoords {
  IVec x;          // centre xbar
  IMat C, Ci;      // coordinates and a rigorous enclosure of their inverse
  IVec s;          // section vector
  capd::interval c;   // section value
};

template <class IVec, class IMat>
BoxCoords<IVec, IMat> loadBoxCoords(const std::string& nm) {
  using capd::interval;
  static const std::vector<double> Dsc = scaling();
  capd::DVector xd = loadVec<capd::DVector>("xbar_" + nm + ".txt");
  capd::DMatrix C2 = loadMat<capd::DMatrix>("C2_" + nm + ".txt");
  if ((int)xd.dimension() != M || (int)C2.numberOfRows() != M || (int)C2.numberOfColumns() != M)
    throw std::runtime_error("wrong dimension of data for box " + nm);
  // The numerical inverse R must be computed with rounding to nearest. Interval operations (filib, SSE)
  // may leave a directed rounding mode in the SSE control register, which makes R less accurate and the
  // enclosure below wider (it stays rigorous for ANY R, but becomes up to 10 times wider).
  std::fesetround(FE_TONEAREST);
  capd::DMatrix Rd = capd::matrixAlgorithms::gaussInverseMatrix(C2);
  IMat IC2(M, M), R(M, M);
  for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) { IC2[i][l] = C2[i][l]; R[i][l] = Rd[i][l]; }
  IMat E = IMat::Identity(M) - R * IC2;
  interval nE(0.), nR(0.);
  for (int i = 0; i < M; ++i) {
    interval x(0.), y(0.);
    for (int l = 0; l < M; ++l) { x += interval(capd::abs(E[i][l]).rightBound()); y += interval(capd::abs(R[i][l]).rightBound()); }
    // rigorous maximum of upper bounds of the row sums
    nE = interval(std::max(nE.rightBound(), x.rightBound()));
    nR = interval(std::max(nR.rightBound(), y.rightBound()));
  }
  if (!(nE < 1.)) throw std::runtime_error("rigorous inverse enclosure failed for box " + nm);
  double del = (nR * nE / (1. - nE)).rightBound();
  BoxCoords<IVec, IMat> b;
  b.x = IVec(M); b.C = IMat(M, M); b.Ci = IMat(M, M); b.s = IVec(M);
  capd::DVector sd = loadVec<capd::DVector>("s_" + nm + ".txt");
  for (int i = 0; i < M; ++i) {
    b.x[i] = xd[i]; b.s[i] = sd[i];
    for (int l = 0; l < M; ++l) { b.C[i][l] = IC2[i][l] / Dsc[i]; b.Ci[i][l] = (R[i][l] + interval(-del, del)) * Dsc[l]; }
  }
  b.c = interval(loadScalar("c_" + nm + ".txt"));
  return b;
}

// Thickness eps of the box in the transversal coordinate z0, such that the box with z0 in [-eps, eps]
// contains the part of the section S = { s.x = c } over the given ranges of z1, ..., z_{M-1}:
// on S we have z0 = (c - s.xbar - sum_{j>=1} (C^T s)_j z_j) / (C^T s)_0.
template <class IVec, class IMat>
double sectionThickness(const BoxCoords<IVec, IMat>& b, const IVec& z) {
  IVec sC = transpose(b.C) * b.s;
  capd::interval num = b.c - b.s * b.x;
  for (int j = 1; j < M; ++j) num -= sC[j] * z[j];
  return capd::abs(num / sC[0]).rightBound();
}


// ---------------------------------------------------------------------------------------------
// Binary cache of the box coordinates (written by prepare_coords, read by phat_image).
// The file stores the endpoints of all intervals bit-exactly, so reading it gives exactly the
// same enclosures as loadBoxCoords (it only avoids recomputing the rigorous inverse in every run).
// Format: "MGHC" magic, int M, then x, s, c, C, Ci as pairs (left, right) of doubles.
// ---------------------------------------------------------------------------------------------
inline std::string coordsCacheName(const std::string& nm) { return "coords_" + nm + ".bin"; }

template <class IVec, class IMat>
void saveBoxCoordsBin(const std::string& nm, const BoxCoords<IVec, IMat>& b) {
  std::ofstream o(coordsCacheName(nm), std::ios::binary);
  auto wr = [&](const capd::interval& v) { double l = v.leftBound(), r = v.rightBound(); o.write((char*)&l, 8); o.write((char*)&r, 8); };
  o.write("MGHC", 4); int m = M; o.write((char*)&m, sizeof(int));
  for (int i = 0; i < M; ++i) wr(b.x[i]);
  for (int i = 0; i < M; ++i) wr(b.s[i]);
  wr(b.c);
  for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) wr(b.C[i][l]);
  for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) wr(b.Ci[i][l]);
  if (!o) throw std::runtime_error("cannot write " + coordsCacheName(nm));
}

template <class IVec, class IMat>
BoxCoords<IVec, IMat> loadBoxCoordsBin(const std::string& nm) {
  std::ifstream in(coordsCacheName(nm), std::ios::binary);
  char mg[4]; int m = 0;
  in.read(mg, 4); in.read((char*)&m, sizeof(int));
  if (!in || std::string(mg, 4) != "MGHC" || m != M)
    throw std::runtime_error("missing or invalid " + coordsCacheName(nm) + " (run prepare_coords first)");
  auto rd = [&]() { double l, r; in.read((char*)&l, 8); in.read((char*)&r, 8); return capd::interval(l, r); };
  BoxCoords<IVec, IMat> b;
  b.x = IVec(M); b.s = IVec(M); b.C = IMat(M, M); b.Ci = IMat(M, M);
  for (int i = 0; i < M; ++i) b.x[i] = rd();
  for (int i = 0; i < M; ++i) b.s[i] = rd();
  b.c = rd();
  for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) b.C[i][l] = rd();
  for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) b.Ci[i][l] = rd();
  if (!in) throw std::runtime_error("truncated " + coordsCacheName(nm));
  return b;
}

}  // namespace mgh
