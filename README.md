# A topological horseshoe in the Mackey–Glass equation - computer-assisted proof

Source code and data for the computer-assisted part of the paper

> A. Gierzkiewicz, R. Szczelina, *Symbolic dynamics in the Mackey–Glass equation for the classical parameter values* (2026).

We prove that the Mackey–Glass equation:

$$x'(t) = \beta\,\frac{x(t-\tau)}{1+x(t-\tau)^n} - \gamma\,x(t),\qquad \beta=2,\ \gamma=1,\ \tau=2,\ n=9.65,$$

has symbolic dynamics on two symbols: there are 14 sets (h-sets with tails) `X, A1, …, A6, B1, …, B7`
in the phase space and 15 covering relations

    X => A1 => A2 => A3 => A4 => A5 => A6 => X        (loop A, 7 steps)
    X => B1 => B2 => B3 => B4 => B5 => B6 => B7 => X  (loop B, 8 steps)

for maps $\hat{P}$ (different for each of the coverings) 
defined as *the first upward crossing of the section of the target set after time* $(n+1)\tau$.

All computations are done in the rescaled equation with delay 1, i.e. for 

$$y'(t) = -2 y(t) + 4 y(t-1)/(1 + y(t-1)^n) \quad y(t) := x(2t).$$ 

The program uses the rigorous integrator for delay differential equations of
[capdDDEs](https://github.com/robsontpm/capdDDEs) (R. Szczelina, P. Zgliczyński) 
in the (p,n)-representation of the phasespace with $p = 128$, $n = 4$
(finite-dimensional part of dimension $M = 641$ plus the tail).

## Contents

| path | what | rigorous? |
|---|---|---|
| `src/mgh.h` | parameters, I/O, coordinates of the boxes with a rigorous enclosure of `C^{-1}`, binary cache of the coordinates | yes |
| `src/fastmul.h` | rigorous product of interval matrices in the midpoint-radius form with directed rounding (Rump) | yes |
| `src/prepare_coords.cpp` | computes once, for every box, the coordinates and the rigorous `C^{-1}` and stores them bit-exactly in `coords_B.bin` | yes |
| `src/phat_image.cpp` | enclosure of $\hat{P}(piece)$ in the coordinates of the target box and, in the same integration, the proof that $\hat{P}$ is well defined (unique transversal upward crossing after time 5); disjointness of two boxes | **yes - the part of the proof** |
| `src/human_check.cpp` | a human written check of the program to compute enclosure of $\hat{P}(piece)$, as described in `src/phat_image.cpp` | independent check, **work in progress** (see below) |
| `src/check_positivity.cpp` | all functions in the 14 boxes take values in $[0.383, 0.872]$, so the boxes lie in the cone of positive functions on which the equation is considered ($x^n$ with $n = 9.65$) | **yes - the part of the proof** |
| `src/disjoint.cpp` | pairwise disjointness of all 14 boxes (91 pairs) | yes |
| `src/close_pairs.cpp` | details for the pairs of boxes lying close to each other (table in the paper) | yes (not needed) |
| `scripts/verify_graph.py` | runs `phat_image` in parallel and compares the enclosures: conditions (CC1)–(CC3) of Lemma 26 in [SZ24] for every edge, section checks, disjointness of A1 and B1 and of the return domains $\hat P^{-1}_{X\to A1}(A1)$, $\hat P^{-1}_{X\to B1}(B1)$ in X | **partly**: compares interval bounds from text files which might be off by machine precision |
| `scripts/run_human_proof.sh` | runs `human_check` in parallel veryfing conditions (CC1)–(CC3) of Lemma 26 in [SZ24] for every covering. | work in progress - compares the sets inside the program using rigorous enclosures and functions from `CAPD` |
| `scripts/human-jobs.txt` | List of jobs to be executed by `run_human_proof`. One may run single commands from this file, instead of running everything in parallel. |  |
| `scripts/check_tails.py` | Checks (CC1) for **all** pieces and edges | **partly**: compares interval bounds from text files which might be off by machine precision |
| `scripts/run_proof.sh` | the whole proof in one command (AI version) - extracts data needed for computation, generates binary exact representation, then runs `verify_graph` and `check_tails`. Needed for human check. | |
| `scripts/figures/` | non-rigorous figure of the paper (loops and boxes on the attractor) | no |
| `src/prep/`, `scripts/prep/`, `data/model.tar.xz.part*` | non-rigorous preparation of the sets: Python model of the attractor and its unstable manifold, shooting for the two loops, monodromies, time-optimal sections, coordinates, sizes; `scripts/prep/run_prep.sh` reproduces `data/` (see [Preparation of the sets](#preparation-of-the-sets-non-rigorous)) | no (documentation only) |
| `data/boxes.tar.xz.part0`, `part1`, `part2` | the archive `boxes.tar.xz` split into parts of 20 MB (`cat data/boxes.tar.xz.part* > boxes.tar.xz`) with `xbar_B`, `C2_B`, `s_B`, `c_B` for the 14 boxes (centres, coordinates, sections) | define the sets |
| `data/sizes/` | `w_B` (half-width in the unstable direction), `r_B` (stable radii), `Xi_B` (tail bounds), `state_graph.npz` | define the sets |
| `data/SHA256SUMS` | checksums of the unpacked data files | |
| `results/` | outputs of the computations (see below) | |

The data files were produced by non-rigorous computations, but they only **define** the sets
(centres, coordinate matrices, sections, sizes). Every inequality of the proof is checked on interval
enclosures computed from these data, so any potential errors that appear in the preparation of the data 
can only make the verification fail. We only need the program `phat_image.cpp` (and `check_positivity.cpp`, `disjoint.cpp`) to be fully
correct; the comparisons of its interval output are done by `verify_graph.py`.
The program `human_check.cpp` is a simpler, independently written check of the same enclosures. It is
still being completed: it does not yet include the thickness of the source box in the direction
transversal to the section (the `TODO` in the code), does not check the orientation of the images of the
two edges, and always exits with status 0, so its output has to be inspected by hand (see below).

### The covering condition

For every edge `SRC => DST` we verify the conditions of Lemma 26 in [SZ24] (one unstable direction):
(CC1) the tail of the image lies in the tail of `DST`; (CC2) the images of the two edges `z1 = ±w_SRC`
lie on opposite sides of the slab `|z1| <= w_DST`; (CC3) **every piece whose image can meet the slab
`|z1| <= w_DST` has the stable part of the image strictly inside the stable radii of `DST`**.
Note that it is not enough to check that the image misses the entry set of `DST` (the form in which
condition (CC3) is stated in Lemma 8 of [GSz25]): the map $P(u,v) = (2u,2)$ on $[-1,1]^2$ misses the
entry set and stretches across in $u$, but has no fixed point.

Moreover, the two loops start from disjoint parts of `X`: the pieces of `X` mapped into the slab of `A1`
are pieces 33–41 of 50 ($z_1 \in [0.32, 0.68]\,w_X$), and those mapped into the slab of `B1` are pieces
9–17 ($z_1 \in [-0.64, -0.28]\,w_X$). (Disjointness of `A1` and `B1` alone would not suffice, since
the maps `X -> A1` and `X -> B1` go to different sections.)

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
make                                   # builds bin/prepare_coords, bin/phat_image, bin/disjoint, bin/close_pairs, bin/human_check, bin/check_positivity
chmod a+x scripts/run_proof.sh         # add necessary permisions
chmod a+x scripts/run_human_proof.sh   # add necessary permisions
scripts/run_proof.sh run 8             # working directory 'run', 8 parallel jobs
scripts/run_human_proof.sh run 8       # working directory 'run', 8 parallel jobs
```

`run_proof.sh` unpacks the data, checks their checksums, and runs the simulation the `./run` folder (it will be created).
You can change the name `run` in the script to your own directory, but then it might contaminate the repository, so we do not
encourage it. You should change 8 to the number of logical processors available in your system (see output of `nproc` terminal command).

1. `prepare_coords`: the coordinates and the rigorous inverses of the 14 boxes (once, about 1 min);
   then `check_positivity`: all functions in the boxes are positive (less than a second);
2. `verify_graph.py --verify`: for each of the 15 edges and each of the 50 pieces of the source box along `z1`
   and its two edges `z1 = ±w` (728 runs of `phat_image` giving 780 enclosures; about 8 s per run with one
   target on one core), the enclosure of the image in the target coordinates and the check that `P-hat` is well
   defined; then the comparisons, including the disjointness of the return domains in `X`;
3. `check_tails.py`: (CC1) for all pieces and edges;
4. `disjoint`: pairwise disjointness of all boxes (a few seconds).

The run prints `ALL BOXES CONSIST OF POSITIVE FUNCTIONS` and ends with `ALL COVERING RELATIONS IN THE GRAPH VERIFIED`, `(CC1) for whole sets: OK`
and `ALL 91 PAIRS DISJOINT`. Total time: about 15 minutes on 32 threads (about 1 hour on 2 cores).

Note: `run_human_proof.sh` is much slower (and is still being completed, see above). You need to check results by hand inside the `./run` directory,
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
mkdir check && cd check && tar xJf ../results/images.tar.xz
cp ../data/sizes/state_graph.npz ../results/disjoint_A1_B1.txt .
python3 ../scripts/verify_graph.py --check-only     # (CC2), (CC3), tails in the slab, section checks (chk_*), return domains
python3 ../scripts/check_tails.py                   # (CC1) for all pieces and edges
```

## Preparation of the sets (non-rigorous)

The data in `data/boxes.tar.xz.part*` and `data/sizes/` were found by the non-rigorous computations below. They are
not a part of the proof (the rigorous programs only use the resulting files, which define the sets), but they can be
reproduced with
```bash
scripts/prep/run_prep.sh prep_run 32            # under an hour on 32 threads; --no-sizes: steps 1-5 only (a few minutes)
scripts/prep/run_prep.sh prep_run 32 --prep-bin DIR   # with the static reference binaries of the preparation programs (see below)
```
which also compares the result with the data of the proof. Steps 1–5 reproduce the centres `xbar_B` bit-exactly; the section
data `s_B`, `c_B` and the coordinate matrices `C2_B`, which also depend on NumPy/LAPACK (eigenvectors, least squares),
agree with `data/` up to a relative difference of about $2\cdot10^{-13}$ (in the original environment: bit-exactly, and
up to $2\cdot10^{-16}$ for `C2_B`).

| step | program | input → output |
|---|---|---|
| 1. Python model of the attractor (Heun scheme, $h = 0.005$, segments on $[-\tau,0]$ as 401 samples) on the section $S^* = \{3x(0) - x(-\tau) = 1.8\}$: attractor points, the fixed point $p_*$ of the Poincaré map $P$ (period $\approx 5.2658$, multipliers $-2.04$, $0.024 \pm 0.187i$), its unstable manifold $W^u(p_*)$ with the parameter $\sigma$, $P(W(\sigma)) = W(\lambda\sigma)$, the one-dimensional model $f$ on the arc $\sigma\in[-21.55, 10.55]$ | `scripts/prep/model/model_1_attractor.py` … `model_5_short_orbits.py` | → `att965.npz`, `fix965S.npz`, `wu965.npz`, `map1d.npz` (saved in `data/model.tar.xz.part*`) |
| 2. initial guesses: the centre of `X` on $W^u(p_*)$ at $\sigma_0 = 0.809$ and the unstable direction $dW/d\sigma$, in the $(p,n)$-representation; the two loops of 7 and 8 steps of $\widehat P$ ($= P^2$) in the model | `scripts/prep/make_initial_guess.py`, `scripts/prep/model/find_loops.py` | `wu965.npz` → `xa.txt`, `ua.txt` (reference copies in `data/prep/`) |
| 3. Newton (secant) shooting of the two loops in capdDDEs | `src/prep/shoot_loops.cpp` | `xa`, `ua` → `X_center.txt`, `X_tangent.txt`, `chain0_j.txt` ($j = 0..7$), `chain1_j.txt` ($j = 0..8$) |
| 4. monodromies along the loops; time-optimal sections (left eigenvector of the monodromy of loop A for the eigenvalue closest to 1, transported backwards along both loops) | `src/prep/jacobians.cpp`, `scripts/prep/sections.py` | → `V_*`, `fP_*`, `sopt_B.txt` |
| 5. derivatives of $\widehat P$ for the optimal sections; coordinate matrices (columns: vector field, unstable vector transported along the loops, projections of the canonical vectors); the data files | `src/prep/jacobians_opt.cpp`, `scripts/prep/coords.py`, `scripts/prep/export_boxes.py` | → `xbar_B`, `C2_B`, `s_B`, `c_B` (= `data/boxes.tar.xz`) |
| 6. sizes: half-widths `w_B` from the stretching along the loops, stable radii `r_B` and tail bounds `Xi_B` iterated as 1.1 × the hulls of the rigorous enclosures of the images until they are self-consistent (3 iterations), then the verification | `src/prepare_coords.cpp`, `scripts/verify_graph.py` (without `--verify`), `scripts/prep/compare_sizes.py` | → `w_B`, `r_B`, `Xi_B`, `state_graph.npz` (= `data/sizes/`) |

Remarks.
* The choice $\sigma_0 = 0.809$ of the centre of `X` (on the upper branch of the arc, where both return loops come
  back close to `X`) was made with a helper script of the original computations that was not kept;
  `find_loops.py` recomputes the two loops for this $\sigma_0$ in the Python model ($t^* = 2.1\cdot10^{-5}$ and
  $-2.9\cdot10^{-5}$, stretching $1.2\cdot10^4$ and $5.1\cdot10^4$), close to the initial guesses written in
  `shoot_loops.cpp` ($1.78\cdot10^{-5}$, $-3.26\cdot10^{-5}$); the Newton shooting converges to the same loops.
* The Newton shooting of step 3 (`shoot_loops`) is very sensitive to its starting data: after the first
  recentring the secant iteration passes through other branches of the return map before it settles. The initial
  guesses `xa`, `ua` come from a least-squares fit of the jets that is ill-conditioned, so other versions of
  NumPy/LAPACK give differences up to $10^{-7}$ in the high-order coefficients, which is enough to send the shooting
  to other loops. Therefore `run_prep.sh` uses the reference initial guesses `data/prep/xa.txt`, `data/prep/ua.txt`
  (computed by `make_initial_guess.py` in the original environment) and prints how far the recomputed ones are;
  `--regen-guess` uses the recomputed ones. With the reference guesses the shooting reproduces the loops of `data/`
  bit-exactly (tested on two machines, capdDDEs `0162b61`, CAPD `93429cd`; `--prep-bin DIR` runs statically linked reference binaries
  of the three preparation programs instead of building them). The rigorous part of the proof does not depend on this.
* With `--model` the Python model is recomputed instead of using the saved files; it agrees with them up to about
  $10^{-8}$ (the parametrisation of $W^u$ depends on the computed multiplier), so the sets then agree with `data/`
  only approximately.
* The sizes in step 6 are computed by the current `phat_image`; the original sizes were found with an earlier,
  slower version of the same computation, so they may differ slightly (`compare_sizes.py` reports the differences).
  In the reproduction (`results/prep_reproduction_log.txt`, 32 threads, under an hour) the half-widths `w_B` agree
  exactly, the tail bounds `Xi_B` up to $10^{-7}$, the stable radii above $10^{-9}$ up to 0.1%, and the smallest radii
  (below $10^{-11}$, high-order jet coefficients) come out up to 25 times smaller, as the current `phat_image` gives
  tighter enclosures there; all 15 covering relations are verified with these sizes too.
  The proof uses exactly the sizes in `data/sizes/`.

## Results (`results/`)

All files except `iteration_log.txt`, `disjoint_A1_B1.txt` and `positivity.txt` come from one full run of `scripts/run_proof.sh` with the code of this
repository (2 cores, 69 minutes):

* `verify_log.txt`, `verify_graph.json` — the verification of all 15 covering relations and of the crossings
  (the keys `return_domains_in_X` and `return_domains_disjoint` were added later by `verify_graph.py --check-only`
  on the published enclosures `images.tar.xz`);
* `disjoint_A1_B1.txt` — the disjointness of `A1` and `B1` (`phat_image A1 disjoint -- B1`, needed by `--check-only`);
* `positivity.txt` — the range of values of the functions in every box (`check_positivity`);
* `prep_reproduction_log.txt` — the log of `scripts/prep/run_prep.sh` reproducing the preparation of the sets (steps 1–6);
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
