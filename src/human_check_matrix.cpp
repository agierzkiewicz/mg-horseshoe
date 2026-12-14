// human_check.cpp --- RIGOROUS part of the proof - human script version.
//
// See docs for phat_image.cpp on the input to the program. 
// 
// This program was written by hand by Robert Szczelina to avoid AI overcomplication
// and to independently check if everything computes as expected. 
// The only whing we share from the original code is the loading of the coordinate frames from bin files.
// The code of this procedure was chacked, and it is correct to all our C++ knownledge.
// On the other hand, any errors in reading data from binary files would be disastrous (in our experience)
// to the overal result of the computations. Therefore, if the data loaded from a bin file is ok, then we will get good  agreement. 
// We also draw the rigorous enclosures as gnupot files, to see if the solutions seems ok between sections.
// 
// Copyright (C) 2026 Anna Gierzkiewicz & Robert Szczelina Licensed under the GNU GPL v3 (see LICENSE).
#include <chrono>
#include <iostream>
#include <fstream>
#include <sstream>
#include <capd/capdlib.h>
#include <capd/ddes/ddeslib.h>
#include <capd/ddeshelper/ddeshelperlib.h>
#include <capd/ddeshelper/DDEHelperRigorous.hpp>
using namespace std;

// those are standard things from capdDDEs.
using capd::interval;
typedef capd::ddes::MackeyGlass<interval, interval> Eq;
typedef capd::ddeshelper::RigorousHelper<Eq, 1> IS;

typedef IS::Vector IVec;                // renaming, as the borrowed readBinData routine uses them
typedef IS::Matrix IMat;                // renaming, as the borrowed readBinData routine uses them

// we define those as global, because the readBinData routine needs them.
const int P = 128;                       // grid points per delay
const int N = 4;                         // order of jets
const int M = 1 + P * (N + 1);           // dimension of the finite-dimensional part (641)
const int REQ_DELAYS = N + 1;            // P-hat: first crossing after time (n+1)*tau = 5 delays

// parameters of the rescaled equation (exact intervals) - this is perfectly fine!
// classical values of params rescaled for tau = 1.
inline capd::interval gammaParam() { return capd::interval(2.); }
inline capd::interval betaParam()  { return capd::interval(4.); }
inline capd::interval nParam()     { return capd::interval(965.) / capd::interval(100.); }   // n = 9.65 (rigorous enclosure)

// the borrowed routine, slightly modified to outr needs.
IS::CoordinateSystem loadBoxCoordsBin(const std::string& set_name) {
    std::ifstream in("coords_" + set_name + ".bin", std::ios::binary);
    char mg[4]; int m = 0; // mg is just a flag (4 bytes) at the begining  of the file to indicate it is the right bin file.
    in.read(mg, 4); in.read((char*)&m, sizeof(int));
    // this is sanity check if we are reading a proper file for this setting.
    if (!in || std::string(mg, 4) != "MGHC" || m != M)
        throw std::runtime_error("missing or invalid data for " + set_name + " (run prepare_coords first)");
    // reads two double number representations, that gives interval left and right bounds.
    auto rd = [&]() { double l, r; in.read((char*)&l, 8); in.read((char*)&r, 8); return capd::interval(l, r); };
    IS::Vector bx(M), bs(M); // mid point of the set (ref), section normal.
    capd::interval bc; // value on the section
    IS::Matrix bC(M, M), bCi(M, M);
    for (int i = 0; i < M; ++i) bx[i] = rd(); // read reference
    for (int i = 0; i < M; ++i) bs[i] = rd(); // read section
    bc = rd();                                // read value on the section
    for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) bC[i][l] = rd();  // read coordinate system (thin matrix)
    for (int i = 0; i < M; ++i) for (int l = 0; l < M; ++l) bCi[i][l] = rd(); // read inverse to the coordinates (rigorous!).
    // if we do not have enough data in the file, we throw
    if (!in) throw std::runtime_error("truncated coords file for " + set_name);
    // build a nice coordinate system, as defined in capdDDEs helper.
    return IS::CoordinateSystem(bx, bs, bc, capd::poincare::MinusPlus, bC, bCi);
}

/////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////
int main(int argc, char** argv) {
    // we adapt the same format for input, just in case. We do not do multiple DST.
    // we keep everything simple. We use capdDDEs to compute Poincare image.
    if (argc < 1) { cerr << "usage: " << argv[0] << " COORDNAME" << endl; return 1; }
    string src_name = argv[1];

    // prepare the system
    IS::ParamsVector params{gammaParam(), betaParam(), nParam(), interval(1.)};
    IS setup(P, N, params, -REQ_DELAYS, 10 * P);
    IS::CoordinateSystem src_coords = loadBoxCoordsBin(src_name);

    IS::Matrix Id = IS::Matrix::Identity(M);
    auto testCinvC = capd::vectalg::subset(Id, src_coords.inverseCoords * src_coords.coords);
    auto testCCinv = capd::vectalg::subset(Id, src_coords.coords * src_coords.inverseCoords);
    std::cout << "Id in C^{-1}*C" << testCinvC << std::endl;
    std::cout << "Id in C*C^{-1}" << testCCinv << std::endl;

    if (testCinvC && testCCinv){ 
        std::cout << "TEST OK" << std:: endl;
        return 0;
    } 
    std::cout << "FAIL!" << std:: endl;
    return -1;
}
