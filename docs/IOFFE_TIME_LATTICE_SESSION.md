# Ioffe-time distributions in PARTONS for lattice QCD data — session notes

Written for hand-over (e.g. to Claude in Slack or a colleague). It summarizes the
conversation that produced the `claude/ioffe-time-partons-tnxs0v` branches, the
design decisions, what was verified and what is still open.

Session: https://claude.ai/code/session_01N21X7ND9kKyfujaFzRRQQg

## 1. Request

> We want to implement Ioffe time in PARTONS so it can use LQCD data easily for
> global fits.

Lattice QCD does not measure PDFs or GPDs in x. It measures equal-time matrix
elements of quark bilinears separated by a space-like distance z, at hadron
momentum p. These depend on the Ioffe time ν = p·z and on z². After
renormalization (ratio to the rest-frame matrix element) they give the
*reduced pseudo-Ioffe-time distribution* 𝔐(ν, z²), related to the light-cone
Ioffe-time distribution (ITD)

    ℳ(ν, μ²) = ∫₋₁¹ dx e^{ixν} F(x, μ²)

by a one-loop matching kernel. To fit lattice data together with exclusive
data, PARTONS therefore needs to evaluate the ITD and the matched pseudo-ITD of
any GPD model at arbitrary (ν, z²).

## 2. Which repositories contain the work

| Repository | Branch | Status |
|---|---|---|
| `camsonne/partons` | `claude/ioffe-time-partons-tnxs0v` | **Core implementation** (commit `b93edca`) + this document |
| `camsonne/partons-example` | `claude/ioffe-time-partons-tnxs0v` | **Examples**: XML scenarios, C++ examples, lattice-data χ² example, toy data (commit `2187193`) |
| `camsonne/Partons-Pytorch-module` | — | untouched (natural place for the differentiable lattice channel of a global fit, see §7) |
| `camsonne/elementary-utils`, `camsonne/numa`, `camsonne/gepard`, `camsonne/ldrdgff` | — | untouched |

Everything needed to *compute* Ioffe-time quantities is in `partons`. Everything
needed to *see how to use it*, including against a lattice data file, is in
`partons-example`. No pull requests were opened.

## 3. Repository survey that drove the design

- PARTONS (v5.0.0) has a strict header/source mirror (`include/partons/...`,
  `src/partons/...`), sources picked up by `file(GLOB_RECURSE)`, C++17.
- Modules self-register with `BaseObjectRegistry::registerBaseObject(new X("X"))`
  in a static `classId`. Abstract module types need a `newXModule` pair in
  `ModuleObjectFactory`; services need a getter in `ServiceObjectRegistry`.
- The cleanest recent vertical slice to copy was `collinear_distribution`
  (kinematic, result, module, service, `KinematicUtils` file reader, batch-size
  property).
- CFF modules show how a module owns a `GPDModule` sub-module and integrates
  over x with NumA functors (`MathIntegratorModule`).
- There was no Ioffe/lattice/quasi/pseudo/Mellin code anywhere, no Fourier
  integrator, no fitting infrastructure and no database layer in the
  open-source tree.

## 4. Design

New vertical slice `ioffe_time`, mirroring `collinear_distribution`:

### Beans (`include/partons/beans/ioffe_time/`)
- `IoffeTimeKinematic(nu, z2, xi, t, MuF2, MuR2)`: ν dimensionless, z² in
  `GeVm2` (default) or `fm2`, ξ and t for generalized (off-forward) ITDs, μF²
  the MS-bar matching scale, μR² the scale of α_s. In XML, `z2`, `xi`, `t` are
  optional and default to 0. Class name for XML: `IoffeTimeKinematic`.
- `IoffeTimeDistributionResult`: for each GPD type two `PartonDistribution`
  objects (real and imaginary parts) so all flavors, the gluon and the
  singlet/non-singlet combinations are available. Helpers:
  `getQuarkDistribution(type, flavor)`, `getGluonDistribution(type)`,
  `getIsovector(type)` (u − d, the combination lattice groups publish).

### Modules (`include/partons/modules/ioffe_time/`)
- `IoffeTimeDistributionModule` (abstract, `ModuleObject` + `MathIntegratorModule`):
  holds the `GPDModule` sub-module (XML key `GPDModule`), performs
  ∫dx K(x) F(x) over [−1, 1] split at x = 0, ±ξ, with a per-call cache of GPD
  evaluations so the model is called once per x node for all partons, both
  components and the singlet/non-singlet pieces. Daughters define the kernel via
  `kernelRealPart(x, isQuark)` / `kernelImaginaryPart(x, isQuark)`.
  Default integrator: adaptive Gauss–Kronrod 21 (`GK21_ADAPTIVE`), changeable with
  the usual `integrator_type` parameter.
- `IoffeTimeDistributionLightCone`: K = e^{ixν}. Works for any ξ, t.
- `IoffeTimeDistributionPseudoNLO`: reduced pseudo-ITD with one-loop matching,

      𝔐(ν, z²) = ∫₀¹ du ℐ(uν, μ²) { δ(1−u) − (α_s C_F/2π) [ B(u) ln(z²μ² e^{2γ_E+1}/4) + D(u) ]₊ }

  with, for unpolarized quarks, B(u) = (1+u²)/(1−u), D(u) = 4 ln(1−u)/(1−u) − 2(1−u)
  (Radyushkin 2018; Izubuchi, Ji, Jin, Stewart, Zhao 2018; Joó et al. 2019).
  Helicity uses the same one-loop kernel; transversity uses B_T = 2u/(1−u),
  D_T = 4 ln(1−u)/(1−u) (HadStruc). Because the relation is linear in ℐ, the
  u-integral is moved into the x-kernel,

      K(w) = e^{iw} − (α_s C_F/2π) ∫₀¹ du [L B(u) + D(u)] (e^{iuw} − e^{iw}),  w = xν,

  so the GPD is still evaluated once per x node; kernel values are cached per x.
  Parameters: `alphaS` (fixed) or a `RunningAlphaStrongModule` sub-module
  (evaluated at μR²); `matchingKernel` = `auto` (from GPD type) | `unpolarized` |
  `helicity` | `transversity`. Requires ξ = 0 and z² > 0 (throws otherwise).
  Gluons are transformed at leading order only.

### Service, wiring, file input
- `IoffeTimeDistributionService`: `computeSingleKinematic`, `computeManyKinematic`
  (threaded, batched), `printResults`. Property `ioffe_time.service.batch.size`
  is optional (default 1000) so old `partons.properties` files keep working.
- `KinematicUtils::getIoffeTimeKinematicFromFile`: `nu|z2|xi|t|MuF2|MuR2`, one
  point per line, optional first line `#none|fm2|none|GeV2|GeV2|GeV2`.
- `ModuleObjectFactory::newIoffeTimeDistributionModule(...)`,
  `ServiceObjectRegistry::getIoffeTimeDistributionService()`.

### XML usage

```xml
<task service="IoffeTimeDistributionService" method="computeManyKinematic">
   <task_param type="GPDType"><param name="value" value="H" /></task_param>
   <kinematics type="IoffeTimeKinematic">
      <param name="file" value="path/to/kinematics_ioffe_time_with_units.csv" />
   </kinematics>
   <computation_configuration>
      <module type="IoffeTimeDistributionModule" name="IoffeTimeDistributionPseudoNLO">
         <param name="matchingKernel" value="auto" />
         <module type="GPDModule" name="GPDGK16"></module>
         <module type="RunningAlphaStrongModule" name="RunningAlphaStrongStandard"></module>
      </module>
   </computation_configuration>
</task>
<task service="IoffeTimeDistributionService" method="printResults"></task>
```

### Conventions to remember
- Real part of the forward unpolarized ITD = cosine transform of q − q̄
  (valence), imaginary part = sine transform of q + q̄, because F(x<0) = −q̄(−x).
- Results are not normalized. The reduced pseudo-ITD is normalized to 1 at ν = 0;
  for u − d this is automatic when the model satisfies the quark-number sum rule,
  for other combinations divide by the same combination at ν = 0.

## 5. Examples (`partons-example`)

- `data/examples/ioffe_time/computeSingleKinematicsForIoffeTimeDistribution.xml`
- `data/examples/ioffe_time/computeManyKinematicsForIoffeTimeDistribution.xml`
- `data/examples/ioffe_time/kinematics_ioffe_time.csv`, `..._with_units.csv`
- `data/examples/ioffe_time/lattice_reduced_pseudo_itd_toy.csv` — format
  `nu|z2[fm2]|Re|dRe|Im|dIm`; **toy numbers, not lattice results**.
- `src/examples.cpp`: `computeSingleKinematicsForIoffeTimeDistribution()`,
  `computeManyKinematicsForIoffeTimeDistribution()`,
  `compareIoffeTimeDistributionWithLatticeData()` (reads the data file, evaluates
  the matched model at the data kinematics, prints a table and the χ² of u − d).
  The last one is the building block for including lattice data in a global fit.
- `bin/partons.properties`: added `ioffe_time.service.batch.size = 1000`.

## 6. Verification done (and not done)

- The container had no Docker daemon and none of the PARTONS third-party
  libraries (Qt/SFML/CLN/GSL/APFEL++/LHAPDF), so **the library was not built and
  nothing was executed inside PARTONS**.
- All new and modified sources (core and examples) pass `g++ -std=c++17
  -fsyntax-only` with the project flags against the real PARTONS, ElementaryUtils
  and NumA++ headers (SFML mutex and LHAPDF headers stubbed).
- A standalone C++ check of the matching mathematics (toy valence PDF): the
  swapped-order kernel agrees with the direct plus-prescription u-convolution to
  1e-11 for ν = 1, 3, 6; ℳ(0) = 1 is preserved; the ⟨x⟩ moment is reproduced from
  the slope of the imaginary part; the pseudo-ITD decreases with z² at fixed ν,
  as seen on the lattice.

First thing to do on a machine with the PARTONS stack: build `partons` and
`partons-example` on the branch, run the two XML scenarios, then
`compareIoffeTimeDistributionWithLatticeData()`.

## 7. Open points and next steps

1. **Check the helicity and transversity kernels** in
   `src/partons/modules/ioffe_time/IoffeTimeDistributionPseudoNLO.cpp`
   (`kernelB`, `kernelD`) against the reference used by the data set you fit;
   they were written from memory of the HadStruc papers.
2. Gluon one-loop matching and the skewed (ξ ≠ 0) one-loop matching are not
   implemented (LO only for gluons; PseudoNLO refuses ξ ≠ 0).
3. Higher-twist O(z²Λ²) corrections are not modelled; add a nuisance term in the
   fit if needed.
4. PARTONS has no minimizer. For the global fit, add a lattice channel to
   `Partons-Pytorch-module`: an `IoffeTimeConvolution` analogous to
   `DVCSConvolution` (linear map with fixed Jacobian cos(x_i ν) w_i / sin(x_i ν) w_i
   on the Gauss–Legendre grid) and an `ObservableKind` for Re/Im pseudo-ITD in
   `ReplicaDataset`, with the matching kernel above applied to the grid weights.
5. Optionally open pull requests for both branches.

## 8. Follow-up of 2026-12-06: skewed matching, first build, first run

Session: https://claude.ai/code/session_01GBL4Vi9DqxMVCsscgJJoVq

Sections 1-7 describe the state of September, when nothing had been compiled. This section supersedes
them where they differ (in particular the remarks "requires xi = 0" and "not built").

### What was added

- **One-loop matching at xi != 0** in `IoffeTimeDistributionPseudoNLO` (pseudo-GPDs). With the generalized
  ITD of the symmetric operator, `I(nu, xi) = int dx e^{i x nu} F(x, xi)`, `nu = P.z`, `P = (p + p')/2`:

      M(nu, xi, z2) = I(nu, xi) - (alpha_s C_F / 2 pi) int_0^1 du int_0^{1-u} dv [L b(u,v) + d(u,v)]
                                  [cos((u-v) xi nu) I((1-u-v) nu, xi) - I(nu, xi)]
      b(u,v) = delta(u) (1-v)/v + delta(v) (1-u)/u + 1,   d(u,v) = 2 delta(u) ln(v)/v + 2 delta(v) ln(u)/u - 2

  (no "+1" and no "-2" for transversity), `L = ln(z2 mu2 e^{2 gamma_E + 1} / 4)`. It is reduced analytically
  to a single integral in the kernel of the x-integral (formula in the class documentation), now done with a
  64-point Gauss-Legendre rule after the change of variable `1 - u = s^4`.
- **x-integration over [0, 1]** with `F(x) + F(-x)` and `F(x) - F(-x)`: the September version integrated
  quarks and antiquarks separately over [-1, 0] and [0, 1], which does not survive the forward limit of
  models with a singular sea. The `plus`/`minus` fields of the result are now the singlet and non-singlet
  parts of the distribution (full = plus + minus). Gluons use x > 0 and the parity of the gluon GPD.
- **`gpdXiMin`** parameter (`setGPDXiMin`): `GPDGK16`/`GPDGK19` throw "Division by zero" at xi = 0, so all
  September examples failed as written. With `gpdXiMin = 1e-4` the kinematics can keep xi = 0.
- **Check program** `test/ioffe_time/ioffe_time_check.cpp` (`-DPARTONS_BUILD_CHECKS=ON`, then `ctest`) and
  `test/ioffe_time/conformal_moments_check.py` (sympy).
- `partons-example`: `gpdXiMin` in the Ioffe-time examples, new scenario
  `computeManyKinematicsForSkewedIoffeTimeDistribution.xml` with `kinematics_ioffe_time_skewed.csv`.

### What was verified (all executed)

- `partons` and `partons-example` compile and link (GCC 13, Ubuntu 24.04; LHAPDF 6.5.4, APFEL++ master,
  ElementaryUtils and NumA++ from the `camsonne` forks, without LibTorch).
- `ioffe_time_check`: 12 checks pass. Among them: module against a brute-force evaluation of the (u, v)
  formula above for a toy GPD with a D-term (xi = 0.1, 0.3, 0.6, nu up to 20): 3e-8; module against the
  u-convolution of the light-cone ITD for GPDGK16 at xi = 0.2, t = -0.3 GeV2: 3e-7; xi -> 0 limit;
  nu = 0 and alpha_s = 0 limits; threads against single evaluation; forward limit of GPDGK16
  (xi = 1e-3 against 1e-4: 3e-5).
- **Evolution of the D-term**: for a D-term with a single Gegenbauer coefficient d_n the dependence of the
  matched pseudo-ITD on mu2 is exactly `gamma_n` times the light-cone ITD, with `gamma_1 = -4/3` and
  `gamma_3 = -157/60` (1e-13). The sympy script shows the same for all conformal moments up to n = 7.
- The three XML scenarios and the three C++ examples of `partons-example` run without error.
  One evaluation (all flavours, real and imaginary parts, GPDGK16) takes about 10 ms.

### What is not verified, and limits

- **Finite part of the kernel at xi != 0.** The terms with delta(u) or delta(v) depend on one variable and are
  fixed by the forward kernel. For the remaining ("box") term the forward limit fixes only its integral at
  fixed u + v; the constant -2 is the form of Radyushkin, Phys. Rev. D 100 (2019) 116011, written from memory
  (arXiv was not reachable from the build machine). Compare with that paper, and with the conventions of the
  lattice data set, before using the finite part quantitatively.
- **Phase convention.** The module assumes quark fields placed symmetrically around the origin. Data defined
  with the operator between 0 and z differ by `exp(+-i xi nu)`.
- **The D-term is a flavour singlet**: it cancels in u - d and sits in the imaginary part of u + d. The kernel
  implemented is the quark non-singlet one. For u + d the one-loop mixing with gluons is missing, and gluons
  are transformed at leading order only. This matters for a d3 extraction from singlet data.
- Helicity and transversity finite parts: still as in September (open point 1 of section 7). For
  transversity the kernel is normalised to the tensor charge at the same scale.
- GPDGK16 gives 0.988 for u - d at nu = 0 (not 1), so "normalised automatically" holds at the 1 % level.
- GPD models that need LHAPDF grids (MMS13, VGG99, ...) were not run: no PDF sets on the build machine.
- `computeManyKinematic` orders results by `IndexId`, as the other services: set it when building a list of
  kinematics by hand (the file reader does it).
- ElementaryUtils requires the locale `en_US.UTF-8` (`locale-gen en_US.UTF-8`), otherwise every PARTONS
  program aborts at start-up.

### Build recipe used

    apt-get install qtbase5-dev libqt5sql5-sqlite libsfml-dev libcln-dev libgsl-dev libeigen3-dev \
                    libxml2-dev gfortran autoconf automake libtool locales && locale-gen en_US.UTF-8
    # LHAPDF (gitlab.com/hepcedar/lhapdf, autoreconf -i, --disable-python), APFEL++ (github.com/vbertone/apfelxx),
    # ElementaryUtils, NumA++ -> $PREFIX ; then, with $PREFIX/bin in PATH:
    cmake -S partons -B build -DCMAKE_PREFIX_PATH=$PREFIX -DCMAKE_INSTALL_PREFIX=$PREFIX -DPARTONS_BUILD_CHECKS=ON
    cmake --build build -j4 && (cd build && ctest) && cmake --install build
