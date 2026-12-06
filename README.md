# A topological horseshoe in the Mackey–Glass equation - computer-assisted proof

Source code and data for the computer-assisted part of the paper

> A. Gierzkiewicz, R. Szczelina, *Symbolic dynamics in the Mackey–Glass equation for the classical parameter values* (2026).

We prove that the Mackey–Glass equation for $$\gamma=1$$,$$\beta=2$$,$$\n=9.65$$,$$\tau=2$$:

$$x'(t) = \beta\,\frac{x(t-\tau)}{1+x(t-\tau)^n} - \gamma\,x(t),\qquad \beta=2,\ \gamma=1,\ \tau=2,\ n=9.65,$$

has symbolic dynamics on two symbols: there are 14 sets (h-sets with tails) `X, A1, …, A6, B1, …, B7`
in the phase space and 15 covering relations

    X => A1 => A2 => A3 => A4 => A5 => A6 => X        (loop A, 7 steps)
    X => B1 => B2 => B3 => B4 => B5 => B6 => B7 => X  (loop B, 8 steps)

for maps $\hat{P}$ (different for each of the coverings) 
defined as *the first upward crossing of the section of the target set after time* $(n+1)\tau$.

All computations are done in the rescaled equation with delay 1, i.e. for 

$$y'(t) = -2 y(t) + 4 y(t-1)/(1 + y(t-1)^n) (y(t) = x(2t).$$ 

The program uses the rigorous integrator for delay differential equations of
[capdDDEs](https://github.com/robsontpm/capdDDEs) (R. Szczelina, P. Zgliczyński) 
in the (p,n)-representation of the phasespace with $p = 128$, $n = 4$
(finite-dimensional part of dimension $M = 641$$ plus the tail).

## Contents

| path | what | rigorous? |
|---|---|---|
| `src/mgh.h` | parameters, I/O, coordinates of the boxes with a rigorous enclosure of `C^{-1}`, binary cache of the coordinates | yes |
| `src/fastmul.h` | rigorous product of interval matrices in the midpoint-radius form with directed rounding (Rump) | yes |
| `src/prepare_coords.cpp` | computes once, for every box, the coordinates and the rigorous `C^{-1}` and stores them bit-exactly in `coords_B.bin` | yes |
| `src/phat_image.cpp` | enclosure of $\hat{P}(piece)$ in the coordinates of the target box and, in the same integration, the proof that $\hat{P}$ is well defined (unique transversal upward crossing after time 5); disjointness of two boxes | **yes - the part of the proof** |
| `src/human_check.cpp` | a human written check of the program to compute enclosure of $\hat{P}(piece)$, as described in `src/phat_image.cpp` | **yes - the part of the proof** |
| `src/disjoint.cpp` | pairwise disjointness of all 14 boxes (91 pairs) | yes |
| `src/close_pairs.cpp` | details for the pairs of boxes lying close to each other (table in the paper) | yes (not needed) |
| `scripts/verify_graph.py` | runs `phat_image` in parallel and compares the enclosures: conditions (CC1)–(CC3) of Lemma 26 in [SZ24] for every edge, section checks, disjointness of A1 and B1 | **partly**: compares interval bounds from text files which might be off by machine precision |
| `scripts/run_human_proof.sh` | runs `human_check` in parallel veryfing conditions (CC1)–(CC3) of Lemma 26 in [SZ24] for every covering. | **yes - the proof** - compares the sets inside the program using rigorous enclosures and functions from `CAPD` |
| `scripts/human-jons.sh` | List of jobs to be executed by `run_human_proof`. One may run single commands from this file, instead of running everything in parallel. |  |
| `scripts/check_tails.py` | Checks (CC1) for **all** pieces and edges | **partly**: compares interval bounds from text files which might be off by machine precision |
| `scripts/run_proof.sh` | the whole proof in one command (AI version) - extracts data needed for computation, generates binary exact representation, then runs `verify_graph` and `check_tails`. Needed for human check. | |
| `scripts/figures/` | non-rigorous figure of the paper (loops and boxes on the attractor) | no |
| `src/prep/`, `scripts/prep/` | non-rigorous preparation: shooting for the two loops, monodromies, time-optimal sections, coordinates | no (documentation only) |
| `data/boxes.tar.xz.part0`, `part1`, `part2` | the archive `boxes.tar.xz` split into parts of 20 MB (`cat data/boxes.tar.xz.part* > boxes.tar.xz`) with `xbar_B`, `C2_B`, `s_B`, `c_B` for the 14 boxes (centres, coordinates, sections) | define the sets |
| `data/sizes/` | `w_B` (half-width in the unstable direction), `r_B` (stable radii), `Xi_B` (tail bounds), `state_graph.npz` | define the sets |
| `data/SHA256SUMS` | checksums of the unpacked data files | |
| `results/` | outputs of the computations (see below) | |

The data files were produced by non-rigorous computations, but they only **define** the sets
(centres, coordinate matrices, sections, sizes). Every inequality of the proof is checked on interval
enclosures computed from these data, so any potential errors that appear in the preparation of the data 
can only make the verification fail. We only need the programs `phat_image.cpp` and/or `human_check.cpp` to be fully
correct. The program `human_check.cpp` is fairly simple and we are confident it is correct, therefore
the non-rigorously generated data is a true witness to the existence of chaos in the Mackey-Glass equation.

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
programs treat the values read as exact (they define the sets). The rigorous computations and computer assisted
proofs are stable to the slight perturbations, so the truncation in data saved in `.txt` format does not destroy
the underlying proof. Moreover, the preparation step converts the text into a native binary format, that is exact. 


## Requirements

* Linux, a C++17 compiler (tested with g++ 13),
* [capdDDEs](https://github.com/robsontpm/capdDDEs) (tested with commit `0162b61`, January 2026) together with
  the CAPD version pinned as its submodule (commit `93429cd`), with MPFR and GMP; the script `ddes-config`
  (flags of `capd-config` plus `-lcapdDDEs`) must be on `PATH`, or set `DDES_CONFIG=/path/to/ddes-config`,
* Python 3 with NumPy (for the driver scripts).

Note: the current repository has capdDDEs as a git submodule, so you can
download it automatically by issuing the following command inside the main repository directory:

``git submodule update --init --recursive``

Then, you may build it together with ``capd``:

``
cd capdDDEs
cp build-conf-bundle.mk build-conf.mk 
chmod a+x tldr.sh
./tldr.sh
``

You might need first to install CAPD dependencies. For debian-like systems, you might use (use with caution!):
``sudo apt-get install libgmp-dev libmpfr-dev libboost-all-dev git cmake autoconf libtool``

If you follow this path, you need to change in the ``Makefile`` in the main proof directory
the lines

``
DDES_CONFIG ?= ddes-config
CXXFLAGS = $(shell $(DDES_CONFIG) --cflags) -Isrc
``

to

``
DDES_CONFIG ?= capdDDEs/bin/capd_build/bin/capd-config
CXXFLAGS = $(shell $(DDES_CONFIG) --cflags) -Isrc -IcapdDDEs/include
``

Or (better) you can pass them to make during the build step with the following command:

``make all DDES_CONFIG=capdDDEs/bin/capd_build/bin/capd-config CXX="g++ -IcapdDDEs/include"``


## Running the proof

```bash
make                                   # builds bin/prepare_coords, bin/phat_image, bin/disjoint, bin/close_pairs
chmod a+x scripts/run_proof.sh         # add necessary permisions
chmod a+x scripts/run_human_proof.sh   # add necessary permisions
scripts/run_proof.sh run 8             # working directory 'run', 8 parallel jobs
scripts/run_human_proof.sh run 8       # working directory 'run', 8 parallel jobs
```

`run_proof.sh` unpacks the data, checks their checksums, and runs the simulation the `./run` folder (it will be created).
You can change the name `run` in the script to your own directory, but then it might contaminate the repository, so we do not
encourage it. You should change 8 to the number of logical processors available in your system (see output of `nproc` terminal command).

1. `prepare_coords`: the coordinates and the rigorous inverses of the 14 boxes (once, about 1 min);
2. `verify_graph.py --verify`: for each of the 15 edges and each of the 50 pieces of the source box along `z1`
   and its two edges `z1 = ±w` (728 runs of `phat_image` giving 780 enclosures; about 8 s per run with one
   target on one core), the enclosure of the image in the target coordinates and the check that `P-hat` is well
   defined; then the comparisons;
3. `check_tails.py`: (CC1) for all pieces and edges;
4. `disjoint`: pairwise disjointness of all boxes (a few seconds).

The run ends with `ALL COVERING RELATIONS IN THE GRAPH VERIFIED`, `(CC1) for whole sets: OK`
and `ALL 91 PAIRS DISJOINT`. Total time: about 15 minutes on 32 threads (about 1 hour on 2 cores).

Note: `run_human_proof.sh` is much slower. You need to check results by hand inside the `./run` directory,
look for files of the form `HUMAN_*`. If there is `FAIL` in any of those files, that means the proof did not succeded,
in such a case please contact us as soon as possible!

A single relation can be checked by hand inside the working directory (default: `./run`), e.g.

```bash
./prepare_coords X A1 B1 A6              # once: coords_X.bin, coords_A1.bin, ...
./phat_image X piece 35 50 -- A1 B1      # piece 35 of 50 of X, images in coordinates of A1 and B1
./phat_image A6 left -- X                # the left edge of A6
```

You might replace `./phat_image` with `./human_check`.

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

If you use this code, please cite the papers:

* A. Gierzkiewicz, R. Szczelina, *Symbolic dynamics in the Mackey–Glass equation for the classical parameter values* (2026). [GSz26]
* A. Gierzkiewicz, R. Szczelina, *Sharkovskii theorem for infinite dimensional dynamical systems.*, Commun. Nonlinear Science and Numer. Sim., Vol. 146 (2025), [GSz25]
* R. Szczelina, P. Zgliczyński, *High-order Lohner-type algorithm for rigorous computation of Poincaré maps in
  systems of delay differential equations with several delays*, Found. Comput. Math. 24 (2024) 1389–1454 [SZ24].

## License

GNU General Public License v3 (see `LICENSE`), the same as `capdDDEs`.
