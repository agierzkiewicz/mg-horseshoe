// prepare_coords.cpp --- RIGOROUS: computes, once for every box, the coordinates C = D^{-1} C2 and the
// rigorous enclosure of C^{-1} (Lemma in mgh.h, loadBoxCoords) and stores them bit-exactly in
// coords_<B>.bin, so that phat_image does not recompute the 641x641 inverse in each of its runs.
//
// usage: ./prepare_coords [B1 B2 ...]     (default: all 14 boxes; input files as for phat_image)
//
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#include <iostream>
#include <capd/capdlib.h>
#include "mgh.h"
using namespace mgh;
int main(int argc, char** argv) {
  std::vector<std::string> names;
  for (int i = 1; i < argc; ++i) names.push_back(argv[i]);
  if (names.empty()) names = boxNames();
  for (auto& nm : names) {
    BoxCoords<capd::IVector, capd::IMatrix> b = loadBoxCoords<capd::IVector, capd::IMatrix>(nm);
    saveBoxCoordsBin(nm, b);
    std::cerr << "coords_" << nm << ".bin written" << std::endl;
  }
  return 0;
}
