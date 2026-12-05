# A topological horseshoe in the Mackey–Glass equation — computer-assisted proof

Source code and data for the computer-assisted part of the paper

> A. Gierzkiewicz, R. Szczelina, *Symbolic dynamics in the Mackey–Glass equation for the classical parameter values* (2026).

We prove that the Mackey–Glass equation

$$x'(t) = \beta\,\frac{x(t-\tau)}{1+x(t-\tau)^n} - \gamma\,x(t),\qquad \beta=2,\ \gamma=1,\ \tau=2,\ n=9.65,$$

has symbolic dynamics on two symbols: there are 14 sets (h-sets with tails) `X, A1, …, A6, B1, …, B7`
in the phase space and 15 covering relations

    X => A1 => A2 => A3 => A4 => A5 => A6 => X        (loop A, 7 steps)
    X => B1 => B2 => B3 => B4 => B5 => B6 => B7 => X  (loop B, 8 steps)

for maps `P-hat` defined as *the first upward crossing of the section of the target set after time (n+1)τ*.

All computations are done in the rescaled equation with delay 1,
`y'(t) = -2 y(t) + 4 y(t-1)/(1 + y(t-1)^n)` (`y(t) = x(2t)`; the rescaling is exact),
with the rigorous integrator for delay differential equations of
[capdDDEs](https://github.com/robsontpm/capdDDEs) (R. Szczelina) based on the
[CAPD](http://capd.ii.uj.edu.pl) library, in the (p,n)-representation with p = 128, n = 4
(finite-dimensional part of dimension M = 641 plus the tail).

## Contents

| path | what | rigorous? |
|---|---|---|
| `src/mgh.h` | parameters, I/O, coordinates of the boxes with a rigorous enclosure of `C^{-1}`, binary cache of the coordinates | yes |
| `src/fastmul.h` | rigorous product of interval matrices in the midpoint-radius form with directed rounding (Rump) | yes |
| `src/prepare_coords.cpp` | computes once, for every box, the coordinates and the rigorous `C^{-1}` and stores them bit-exactly in `coords_B.bin` | yes |
| `src/phat_image.cpp` | enclosure of `P-hat(piece)` in the coordinates of the target box and, in the same integration, the proof that `P-hat` is well defined (unique transversal upward crossing after time 5); disjointness of two boxes | **yes — the proof** |
| `src/disjoint.cpp` | pairwise disjointness of all 14 boxes (91 pairs) | yes |
| `src/close_pairs.cpp` | details for the pairs of boxes lying close to each other (table in the paper) | yes (not needed) |
| `scripts/verify_graph.py` | runs `phat_image` in parallel and compares the enclosures: conditions (CC1)–(CC3) of Lemma 26 in [SZ24] for every edge, section checks, disjointness of A1 and B1 | compares interval bounds |
| `scripts/check_tails.py` | (CC1) for **all** pieces and edges | compares interval bounds |
| `scripts/run_proof.sh` | the whole proof in one command | |
| `scripts/figures/` | non-rigorous figure of the paper (loops and boxes on the attractor) | no |
| `src/prep/`, `scripts/prep/` | non-rigorous preparation: shooting for the two loops, monodromies, time-optimal sections, coordinates | no (documentation only) |
| `data/boxes.tar.xz.part0`, `part1`, `part2` | the archive `boxes.tar.xz` split into parts of 20 MB (`cat data/boxes.tar.xz.part* > boxes.tar.xz`) with `xbar_B`, `C2_B`, `s_B`, `c_B` for the 14 boxes (centres, coordinates, sections) | define the sets |
| `data/sizes/` | `w_B` (half-width in the unstable direction), `r_B` (stable radii), `Xi_B` (tail bounds), `state_graph.npz` | define the sets |
| `data/SHA256SUMS` | checksums of the unpacked data files | |
| `results/` | outputs of the computations (see below) | |

The data files were produced by non-rigorous computations, but they only **define** the sets
(centres, coordinate matrices, sections, sizes). Every inequality of the proof is checked on interval
enclosures computed from these data, so errors in the preparation can only make the verification fail.

### The sets

Box `B` is
`{ xbar_B + C_B z : z0 ∈ [-ε_B, ε_B], z1 ∈ [-w_B, w_B], |z_j| ≤ r_{B,j} (j ≥ 2) }` with tail `|ξ_j| ≤ Xi_{B,j}`,
where `C_B = D^{-1} C2_B`, `D = diag(h^q)` (`q` = order of the coefficient, `h = 1/128`), `z0` is the coordinate
along the vector field (transversal to the section `S_B = { s_B·x = c_B }`; `ε_B ≈ 10^{-13}` is chosen so that
the box contains the part of `S_B` over the given ranges), `z1` the unstable coordinate and `z2, …, z640` the
stable ones. The h-set used in the proof is the part of the box lying in the section `S_B`.

### File formats

Vectors: the dimension in the first line, then one number per line. Matrices: `rows cols` in the first line,
then the rows. All numbers are written with 17 significant digits and read as `double`; the rigorous
programs treat the values read as exact (they define the sets).

## Requirements

* Linux, a C++17 compiler (tested with g++ 13),
* [capdDDEs](https://github.com/robsontpm/capdDDEs) (tested with commit `0162b61`, January 2026) together with
  the CAPD version pinned as its submodule (commit `93429cd`), with MPFR and GMP; the script `ddes-config`
  (flags of `capd-config` plus `-lcapdDDEs`) must be on `PATH`, or set `DDES_CONFIG=/path/to/ddes-config`,
* Python 3 with NumPy (for the driver scripts).

## Running the proof

```bash
make                                   # builds bin/prepare_coords, bin/phat_image, bin/disjoint, bin/close_pairs
scripts/run_proof.sh run 32            # working directory 'run', 32 parallel jobs
```

`run_proof.sh` unpacks the data, checks their checksums, and runs

1. `prepare_coords`: the coordinates and the rigorous inverses of the 14 boxes (once, about 1 min);
2. `verify_graph.py --verify`: for each of the 15 edges and each of the 50 pieces of the source box along `z1`
   and its two edges `z1 = ±w` (728 runs of `phat_image` giving 780 enclosures; about 8 s per run with one
   target on one core), the enclosure of the image in the target coordinates and the check that `P-hat` is well
   defined; then the comparisons;
3. `check_tails.py`: (CC1) for all pieces and edges;
4. `disjoint`: pairwise disjointness of all boxes (a few seconds).

The run ends with `ALL COVERING RELATIONS IN THE GRAPH VERIFIED`, `(CC1) for whole sets: OK`
and `ALL 91 PAIRS DISJOINT`. Total time: about 15 minutes on 32 threads (about 1 hour on 2 cores).

A single relation can be checked by hand, e.g.

```bash
./prepare_coords X A1 B1 A6              # once: coords_X.bin, coords_A1.bin, ...
./phat_image X piece 35 50 -- A1 B1      # piece 35 of 50 of X, images in coordinates of A1 and B1
./phat_image A6 left -- X                # the left edge of A6
```

### Performance notes

Compared with the first version of the code (which used `RigorousHelper::poincare` and `toCoords` of capdDDEs
directly), one run of `phat_image` is about 4 times faster, with the same enclosures up to about 0.1% of their
widths:

* the set is integrated **once**: the step-by-step check of the crossings (needed anyway for the proof that
  `P-hat` is well defined) also locates the crossing step, and the crossing time is enclosed by a few simplified
  Newton steps and a short bisection of the endpoints (about 18 evaluations of the solution inside the step,
  instead of about 80 in the bisection to `1e-14` of the library Poincaré map);
* the coordinates of the boxes with the rigorous inverse of the 641×641 matrices are computed **once**
  (`prepare_coords`) instead of in every run;
* the two 641×641 interval matrix products in the change of coordinates use the midpoint-radius formula with
  directed rounding (`src/fastmul.h`), about 5 times faster than the entrywise interval product, with the
  same enclosures up to rounding.

The numerical inverse used in the enclosure of `C^{-1}` is computed with rounding to nearest set explicitly:
interval operations (filib with SSE) may leave a directed rounding mode in the SSE control register, which
made the inverse (still rigorous) up to 10 times less tight when it was computed after other interval operations.

To re-check the comparisons on the published enclosures without recomputing them:

```bash
mkdir check && cd check && tar xJf ../results/images.tar.xz && cp ../data/sizes/state_graph.npz .
python3 ../scripts/verify_graph.py --check-only     # (CC2), (CC3), tails in the slab, section checks (chk_*)
python3 ../scripts/check_tails.py                   # (CC1) for all pieces and edges
```

## Results (`results/`)

All files except `iteration_log.txt` come from one full run of `scripts/run_proof.sh` with the code of this
repository (2 cores, 69 minutes):

* `verify_log.txt`, `verify_graph.json` — the verification of all 15 covering relations and of the crossings;
* `images.tar.xz` — the 780 enclosures `img_SRC_TAG__DST.txt` (image in target coordinates, tail, return time)
  and the 780 files `chk_SRC_TAG__DST.txt` of the section checks;
* `check_tails.txt` — (CC1) for all pieces and edges;
* `disjoint_all.txt`, `close_pairs.txt` — disjointness of the boxes;
* `iteration_log.txt` — the earlier run (first version of the code) in which the stable radii and tails stored in
  `data/sizes` were chosen (3 iterations); it is not needed to verify the proof.

## Citing

If you use this code, please cite the paper above and the papers on the integrator:

* R. Szczelina, P. Zgliczyński, *Algorithm for rigorous integration of delay differential equations and the
  computer-assisted proof of periodic orbits in the Mackey–Glass equation*, Found. Comput. Math. 18 (2018) 1299–1332;
* R. Szczelina, P. Zgliczyński, *High-order Lohner-type algorithm for rigorous computation of Poincaré maps in
  systems of delay differential equations with several delays*, Found. Comput. Math. 24 (2024) 1389–1454 [SZ24].

## License

GNU General Public License v3 (see `LICENSE`), the same as capdDDEs.
