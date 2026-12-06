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

// adapted from phat_image.cpp. It is ok too.
capd::DVector loadDVector(const std::string& filepath) {
  std::ifstream in(filepath); int dimension = -1; in >> dimension;
  if (!in || dimension < 0 || dimension > 100000) throw std::runtime_error("cannot read vector file '" + filepath + "' (missing or corrupted)");
  capd::DVector v(dimension); 
  for (int i = 0; i < dimension; ++i) { in >> v[i]; }
  return v;
}
// same as one before.
inline double loadScalar(const std::string& filepath) { return loadDVector(filepath)[0]; }

/////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////
int main(int argc, char** argv) {

    capd::DVector a(3);
    capd::IVector b (a);

    // we adapt the same format for input, just in case. We do not do multiple DST.
    // we keep everything simple. We use capdDDEs to compute Poincare image.
    if (argc < 5) { cerr << "usage: " << argv[0] << " SRC MODE [i m] -- DST1" << endl; return 1; }
    string src_name = argv[1];
    string mode = argv[2];
    int dst_argv_pos = 4;
    int piece_i = 0;
    int pieces_m = 1;
    if (mode == "piece"){
        if (argc < 7) { cerr << "usage: " << argv[0] << " SRC MODE [i m] -- DST1" << endl; return 1; }
        piece_i = atoi(argv[3]);
        pieces_m = atoi(argv[4]);
        dst_argv_pos = 6;
    }
    // we skip argv[dst_argv_pos-1] == '--'.
    string dst_name = argv[dst_argv_pos];

    // prepare the system
    IS::ParamsVector params{gammaParam(), betaParam(), nParam(), interval(1.)};
    IS setup(P, N, params, -REQ_DELAYS, 10 * P);
    IS::CoordinateSystem src_coords = loadBoxCoordsBin(src_name);
    IS::CoordinateSystem dst_coords = loadBoxCoordsBin(dst_name);

    // load radiuses for both sets.
    double in_src_w = loadScalar("w_" + src_name + ".txt");            // unstable radius
    capd::DVector in_src_rs = loadDVector("r_" + src_name + ".txt");   // just stable part
    capd::DVector in_src_Xi = loadDVector("Xi_" + src_name + ".txt");  // Xi - remainder part.
    double in_dst_w = loadScalar("w_" + dst_name + ".txt");
    capd::DVector in_dst_rs = loadDVector("r_" + dst_name + ".txt");  
    capd::DVector in_dst_Xi = loadDVector("Xi_" + dst_name + ".txt");

    // dst is simple, we always make the whole set:
    // note: dx means the shift from reference! So we leave it as (0,...,0)! CoordinateFrame takes care to make the set nice.
    IS::Vector dst_dx(M);
    IS::Vector dst_r0 (in_dst_rs); dst_r0[1] = in_dst_w; dst_r0 *= capd::interval(-1.,1.);
    IS::Vector dst_Xi (in_dst_Xi); dst_Xi *= capd::interval(-1.,1.); // this is probably huge overestimate, but it seems it works.

    // src depends on the mode:
    IS::Vector src_dx(M);
    IS::Vector src_r0 (in_src_rs); src_r0 *= capd::interval(-1.,1.); 
    IS::Vector src_Xi (in_src_Xi); src_Xi *= capd::interval(-1.,1.); 
    auto w = in_src_w;
    capd::interval piece (
        (-w + 2.0 * w * double(piece_i) / double(pieces_m)),
        (piece_i + 1 == pieces_m ? w : -w + 2.0 * w * double(piece_i + 1) / double(pieces_m))
    );
    // all pieces cover the interval -w, w exactly.
    // getting mid of it and putting rest to r0 is a good way and AI got it right.
    if (mode == "left"){
        src_dx[1] = -w;
    } else if (mode == "right"){ 
        src_dx[1] = +w;
    } else { // assume piece
        src_dx[1] = piece.mid();
        src_r0[1] = piece - piece.mid();
    }
    std::cout << "Strting a piece " << src_name << dst_name << ": " << piece << " " << piece.mid() << std::endl;

    // TODO: implement correction in the direction of the section.


    // we use the same mode, we add human for identification.
    string tag = mode; if (mode == "piece") tag += "_" + to_string(piece_i);

    // compute image
    IS::Solution X0 = setup.dataToSolution(src_coords, src_dx, src_r0, src_Xi); 
    IS::Section dst_section(setup.d(), setup.p(), setup.n(), dst_coords.vsection, dst_coords.secvalue); // in the destination, important!
    IS::Solver solver = setup.makeSolver();
    IS::Solution PX(X0); PX *= 0.;
    unsigned int steps; IS::Real t_P, epsi;

    auto curve = setup.poincare(dst_section, capd::poincare::MinusPlus, X0, t_P, steps, epsi, PX);
    IS::Vector Pdx(M), Pr0(M), PXi(P); setup.toCoords(PX, dst_coords, Pdx, Pr0, PXi);
    // the image in the dst coordinates is expressed as Pdx + Pr0 (with respect to dst.reference!). 
    // Therefore we need to compare this with the dst_r0 only.
    Pr0 += Pdx;

    // compare rigorously Pr0 with dst.r0.
    int bad_Xi = 0;
    int bad_r0 = 0;
    std::string u_state = "unknown";
    ofstream deb("HUMAN_" + src_name + "_" + tag + "__" + dst_name + ".txt"); deb.precision(17);
    if (Pr0[1].subset(dst_r0[1])) u_state = "subset";
    if (dst_r0[1].subset(Pr0[1])) u_state = "supset";
    if (Pr0[1] < dst_r0[1]) u_state = "left";
    if (Pr0[1] > dst_r0[1]) u_state = "right";        
    deb << "at " << 1 << " (unstable)\n";
    deb << "  Pr0    = " << Pr0[1] << "\n";
    deb << "  dst_r0 = " << dst_r0[1] << "\n";
    deb << "  result = " << u_state;
    for (int  i = 2; i < M; ++i) { 
        auto fail = (!Pr0[i].subset(dst_r0[i])); 
        deb << "at " << i << " (stable)\n";
        deb << "  Pr0    = " << Pr0[i] << "\n";
        deb << "  dst_r0 = " << dst_r0[i] << "\n";
        deb << "  result = " << (fail ? "FAIL" : "OK") << "\n"; 
        bad_r0 += fail;
    }
    for (int  i = 0; i < PXi.dimension(); ++i) { 
        auto fail = (!PXi[i].subset(dst_Xi[i])); 
        deb << "at " << i << "(remainder)\n";
        deb << "  PXi    = " << PXi[i] << "\n";
        deb << "  dst_Xi = " << dst_Xi[i] << "\n";
        deb << "  result = " << (fail ? "FAIL" : "OK") << "\n";         
        bad_Xi += fail;
    }
    deb.close();
    cout << src_name << " " << tag << " -> " << dst_name << ": t_P = " << t_P << " steps=" << steps << ", epsi=" << epsi<< ", u state=" << u_state << ", bad r0=" << bad_r0 << " bad Xi=" << bad_Xi << " " << (bad_Xi + bad_r0 ? "FAIL" : "OK") << endl;

    return 0;
}
