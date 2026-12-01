---
title: 'Meraxes: a semi-analytic model of galaxy formation coupled to reionization and the 21-cm signal'
tags:
  - C
  - MPI
  - astronomy
  - cosmology
  - galaxy formation
  - reionization
  - 21-cm
authors:
  - name: Yuxiang Qin
    orcid: 0000-0002-4314-1810
    corresponding: true
    affiliation: 1
  - name: Fatma Shaban
    # orcid: TODO (none found in the ORCID registry)
    affiliation: 1  # TODO
  - name: Shihai Zhu
    orcid: 0009-0001-6409-0012
    affiliation: 1
  - name: Emanuele M. Ventura
    orcid: 0000-0003-3502-4929
    affiliation: 2  # TODO
  - name: Bradley Greig
    orcid: 0000-0002-4085-2094
    affiliation: 2  # TODO
  - name: Gregory B. Poole
    orcid: 0000-0003-1777-7388
    affiliation: 2  # TODO
  - name: Paul M. Geil
    # orcid: TODO (none found in the ORCID registry)
    affiliation: 2  # TODO
  - name: Yisheng Qiu
    orcid: 0000-0002-7716-1094
    affiliation: 2  # TODO
  - name: Sreedhar Balu
    orcid: 0000-0002-5281-5151
    affiliation: 2  # TODO
  - name: James E. Davies
    orcid: 0000-0001-9688-4071
    affiliation: 2  # TODO
  - name: Han-Seek Kim
    # orcid: TODO (none found in the ORCID registry)
    affiliation: 2  # TODO
  - name: J. Stuart B. Wyithe
    orcid: 0000-0001-7956-9758
    affiliation: 1
  - name: Simon J. Mutch
    orcid: 0000-0002-3166-4614
    affiliation: 2  # TODO: current affiliation
affiliations:
  - name: Research School of Astronomy and Astrophysics, Australian National University, Australia  # TODO: check
    index: 1
  - name: School of Physics, The University of Melbourne, Australia  # TODO: check per author
    index: 2
date: 23 October 2026
bibliography: paper.bib
---

# Summary

Meraxes is a semi-analytic model of galaxy formation built for the first billion years
of cosmic history. It follows the baryons in dark matter haloes along merger trees from
cosmological N-body simulations: gas infall and cooling, star formation, supernova and
black-hole feedback, galaxy mergers and chemical enrichment. At every snapshot the
galaxies it has formed become the sources of a semi-numerical calculation of the
intergalactic medium (IGM) on a three-dimensional grid covering the same volume. That
calculation follows the ionization and thermal state of hydrogen through cosmic dawn and
the epoch of reionization (EoR) and predicts the 21-cm signal. Its results feed back on the
galaxies as photoheating in ionized regions suppresses gas accretion onto
low-mass haloes. Galaxies and the IGM therefore evolve together and self-consistently.

Meraxes is written in C, parallelized with MPI, and released under the GPL-3.0 license.
Two companion packages complete it: DRAGONS [@dragons], a Python package for reading and
analysing its output, and sector [@sector], a library that computes galaxy spectral
energy distributions and magnitudes.

# Statement of need

Galaxies are now observed beyond redshift 10, and radio interferometers aim to measure
the 21-cm signal from the same epoch. Interpreting both requires models that connect
individual galaxies to the ionization and thermal structure of the IGM. These models
must cover volumes large enough to sample reionization, hundreds of comoving
megaparsecs across, and run fast enough to be repeated many times when fitting data.
Radiation-hydrodynamic simulations resolve the relevant physics but are too expensive
for either.

Meraxes fills this gap. Galaxy histories come from merger trees, so star formation,
feedback and enrichment reflect how each galaxy assembled. The IGM is computed with fast
excursion-set methods [@mesinger2011] on a grid that is spatially matched to the
galaxies. The code is aimed at researchers in high-redshift galaxy formation and 21-cm
cosmology who need galaxy populations and IGM observables from one consistent model. A
single run produces, for example, ultraviolet, [O III] and X-ray luminosity functions
alongside 21-cm power spectra and light-cones (\autoref{fig:uvlf} and
\autoref{fig:lightcones}).

![Rest-frame ultraviolet luminosity functions of galaxies (blue) and of accreting black
holes (red) from $z = 15$ to $5$, in a Meraxes model of the 210 $h^{-1}$ Mpc volume with
merger trees augmented to the atomic-cooling limit [@qin2026]. Symbols show the observed
luminosity functions of galaxies (blue), of faint active galactic nuclei found by JWST
(orange) and of quasars (red), as compiled by @qin2026.\label{fig:uvlf}](uvlf.png){ width=100% }

![Light-cones of the 21-cm brightness temperature, $\delta T_{\rm b}$, from $z \approx 30$
to $5$ in the 210 $h^{-1}$ Mpc simulations of @balu2023. L210 uses the merger trees of the
N-body simulation itself; L210_AUG extends them to haloes at the atomic-cooling limit with
the Monte Carlo algorithm darkforest [@qiu2021]; L210_AUG_lowX and L210_AUG_highX give
galaxies 100 times less and 100 times more soft X-ray luminosity per unit star formation
rate than L210_AUG. The gas is seen in absorption (red to yellow) until X-ray heating turns
the signal to emission (blue), and the signal vanishes inside ionized regions (black). With
weak X-ray heating (lowX), the gas never goes into emission.\label{fig:lightcones}](lightcones.jpg){ width=100% }

# State of the field

Semi-numerical 21-cm codes such as 21cmFAST [@mesinger2011; @murray2020] compute the IGM very efficiently. They describe the sources with analytic relations between halo mass and star formation rather than as individual galaxies with
assembly histories.

Established semi-analytic models, including L-Galaxies [@henriques2015], SAGE
[@croton2016] and Shark [@lagos2018], model galaxies in detail but treat reionization as
a uniform, prescribed background. 

Meraxes was designed from its first release [@mutch2016] to couple the two: it runs a
semi-analytic model on the merger trees of an N-body simulation together with a
semi-numerical reionization scheme, so that reionization feedback acts on the galaxies
that drive it. ASTRAEUS [@hutter2021] later took a similar approach. Meraxes has since
been extended to follow the IGM through cosmic dawn, with X-ray heating,
Lyman-$\alpha$ coupling and the spin temperature [@balu2023]. It also models Population
III star formation in minihaloes, with Lyman–Werner feedback and metal enrichment
[@ventura2024; @ventura2025]. A single run therefore predicts the galaxy population,
reionization and the full 21-cm signal.

# Software design

Meraxes advances every galaxy in the volume one snapshot at a time. Galaxy physics and
the IGM calculation use two different parallel decompositions:

- **Galaxies.** Haloes are grouped into *forests*: sets of merger trees linked by mergers
  or by sharing a friends-of-friends group. Each forest lives entirely on one MPI rank,
  so the galaxy physics needs no communication. Forests are assigned to ranks using
  per-forest statistics computed in advance, which balance the work and bound the memory
  each rank needs.
- **IGM grids.** The radiation grids are divided into slabs for parallel Fourier
  transforms with FFTW. At each snapshot, galaxies deposit their star
  formation and black-hole accretion onto the grids. The excursion-set filtering of
  21cmFAST [@mesinger2011; @murray2020] is then applied in Fourier space, and the resulting
  ionization and feedback fields are returned to the galaxies on their own ranks.

**Inputs and outputs.** Meraxes reads merger trees from gbpTrees [@poole2017] and from
VELOCIraptor and TreeFrog [@elahi2019a; @elahi2019b]. This includes augmented trees,
such as those extended to lower-mass haloes with the Monte Carlo algorithm darkforest
[@qiu2021] or super-resolved with a generative model [@brennan2025]. It also reads
density and velocity grids from the N-body simulation. Output is written with parallel
HDF5, in one file per rank plus a master file that links them. It includes galaxy
catalogues, IGM grids (ionization, gas temperature, spin temperature and 21-cm
brightness temperature), 21-cm power spectra and light-cones, and mass and luminosity
functions.

**Performance.** \autoref{fig:timing} shows the time Meraxes records for each phase at
every snapshot, on one node of the Gadi supercomputer at NCI Australia with two 24-core
Intel Xeon Platinum 8268 processors at 2.9 GHz. With the full 21-cm calculation, the IGM
limits a run: the ionization and spin-temperature calculations take two-thirds of the 5 h
L210_aug run. Both can be switched off, leaving the reading of the merger trees as the
main cost, as the galaxy physics is cheap (2% of this run, against 12% for the trees). On
the 10 $h^{-1}$ Mpc test box L10 [@testdata], 48 ranks run 14 times faster than one
(\autoref{fig:scaling}). The galaxy physics speeds up 30 times and the IGM calculation
about 20 times, but reading the trees does not speed up, because every rank receives all
of each snapshot's trees. The [Meraxes
Guide](https://meraxes-docs.readthedocs.io/en/latest/performance.html) describes these
tests in detail.

![Wall-clock time of each phase per snapshot (top) and cumulative (bottom) for L210_aug
and L10 on 48 MPI ranks. Output is written only at the marked snapshots. Other includes
the 21-cm maps, light-cones and load imbalance.\label{fig:timing}](timing.png){ width=100% }

![Strong scaling on L10: total time of each phase, excluding set-up (left), and parallel
efficiency (right). Points are medians of three runs and bars their
range.\label{fig:scaling}](scaling.png){ width=100% }

**Configuration.** Run parameters come from text files layered over a defaults file and
a per-simulation file. Optional physics that changes the galaxy data structure is
selected at compile time with CMake, so runs that don't use it pay no memory for it:

- `USE_MINI_HALOS`: molecular cooling in minihaloes, Population III star formation,
  Lyman–Werner feedback and metal enrichment of the IGM [@ventura2024; @ventura2025].
- `CALC_MAGS`: galaxy magnitudes computed during the run with sector, including dust
  attenuation [@qiu2019], in rest-frame bands or in HST and JWST filters (`USE_HST`,
  `USE_JWST`).
- `USE_STOCHASTICITY`: galaxy-to-galaxy scatter in the escape fraction of ionizing
  photons and in X-ray luminosity, and recalibration of the source properties.

**Parameter inference.** Meraxes can also be built as a shared library. In this mode it
keeps haloes and grids in memory between runs, so an external driver can re-run the
model with new parameters without reading the merger trees again. Mhysa, a companion
Python package, uses this to connect Meraxes to Python samplers and optimisers for
Bayesian parameter inference [@mutch2024]; it is not yet publicly released.

**Testing and documentation.** Unit tests built with Criterion check individual physics
routines. A regression suite runs six physics configurations on a public 10 $h^{-1}$ Mpc
test set [@testdata]. It compares summary statistics against stored references:
distribution functions, quantiles of galaxy properties, grid statistics and 21-cm power
spectra. GitHub Actions builds each compile-time configuration with the address and
undefined-behaviour sanitizers, runs both suites and checks the code formatting. The
Meraxes Guide on Read the Docs documents building and running the code, every parameter
and output field, and the equations it implements. It includes a worked example that runs
Meraxes on the public test set and reads its output.

# Research impact statement

Meraxes is the galaxy-formation engine of the Dark-ages Reionization and Galaxy
Formation Simulation (DRAGONS) programme [@poole2016; @mutch2016]. It has been used to
study:

- the suppressed growth of haloes during reionization [@qin2017a]
- the contribution of quasars to reionization [@qin2017b]
- the ionizing-photon budget of galaxies [@duffy2017]
- the thermal memory of reionization [@davies2019]
- infrared excess and dust [@qiu2019]
- high-redshift black holes [@marshall2020]
- the thermal and reionization history of a large volume [@balu2023]
- Population III star formation and its imprint on the 21-cm signal [@ventura2024; @ventura2025]
- the evolution of the ionizing escape fraction, inferred jointly from galaxy and
  reionization observations [@mutch2024]
- analogues of the galaxies JWST has found at $z \gtrsim 12$ [@qin2023]
- the robustness of reionization histories inferred from the Lyman-$\alpha$ forest
  [@qin2026]
- the impact of galaxy-to-galaxy stochasticity on reionization and the 21-cm signal
  [@zhu2026]

<!-- TODO: give the number of papers in the public ADS library of Meraxes papers
(https://ui.adsabs.harvard.edu/public-libraries/CWUcYnt3TsmG6BuOKjR0Fw) and note any
users outside the core team. -->

The code has been developed openly since 2013 by contributors at several Australian
institutions, and its history is preserved in the public repository.

# AI usage disclosure

<!-- TODO: every author should check this statement and add any other use (for example
in the documentation or earlier code). -->

Generative AI was used in preparing this submission. In 2026, Claude Code (Anthropic,
using the Claude Opus 5.5 model) was used to implement the regression-test suite, the
continuous-integration workflows and the formatting tools, to fix and review code changes
in recent pull requests, and to update the documentation. GitHub Copilot was also used to
review pull requests. However, the authors reviewed all AI-generated code and text. Code
changes were built and tested on the CI and on the authors' own computing systems, and
every bibliographic entry was checked against its DOI record. All scientific and design
decisions were made by the authors.

# Acknowledgements

The development of Meraxes has received continuous support from the Australian Research
Council (ARC), including J.S.B.W.'s Australian Laureate Fellowship (FL110100072) and the
ARC Centre of Excellence for All Sky Astrophysics in 3 Dimensions (ASTRO 3D; project
number CE170100013). Over this period S.J.M. started Meraxes and led its development,
with contributions from several team members, some of whom have since left astronomy.
Y.Q.'s Discovery Early Career Researcher Award (DECRA; DE240101129) supports its current
development, which Y.Q. now leads with ongoing contributions from F.S. and S.Z.

<!-- TODO: consider acknowledging computing (e.g. Gadi at NCI Australia and OzSTAR at
Swinburne). -->

# References
