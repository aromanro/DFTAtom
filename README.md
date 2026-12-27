# DFTAtom
Density Functional Theory in real space, for atoms, both LDA and LSDA

[![Codacy Badge](https://api.codacy.com/project/badge/Grade/66cd351488564b69b2d4fba2b3aa0435)](https://app.codacy.com/gh/aromanro/DFTAtom?utm_source=github.com&utm_medium=referral&utm_content=aromanro/DFTAtom&utm_campaign=Badge_Grade_Settings)
[![CodeFactor](https://www.codefactor.io/repository/github/aromanro/dftatom/badge/master)](https://www.codefactor.io/repository/github/aromanro/dftatom/overview/master)

Description is on the Computational Physics Blog: https://compphys.go.ro/dft-for-an-atom/

### TOOLS

The project compiles on Windows with Visual Studio 2026 (the code can be compiled with older versions starting with VS 2015, but it's currently maintained with VS 2026 and C++ 17 or higher).

### LIBRARIES

The program requires the typical VC++ runtime libraries.
Additional library: wxWidgets https://wxwidgets.org/.

### PROGRAM IN ACTION

[![Program video](https://img.youtube.com/vi/0wgJyz-M9mI/0.jpg)](https://youtu.be/0wgJyz-M9mI)

### Radial grid

The default exponential grid uses **12 multigrid levels, a maximum radius of 28 bohr and a grid parameter of 0.0024**. This keeps 4,096 intervals. The larger box captures more of the outer orbitals, while the stronger exponential spacing places more points close to the nucleus.

Existing installations keep their saved settings. In the Options dialog, choose **Grid defaults** and then **OK** to apply these three values without changing the atom, mixing or calculation method.

To refine the grid, keep the same radius and halve the grid parameter for each additional level. For example, use 13 levels with 0.0012 or 14 with 0.0006. See the [accuracy and timing comparison](tests/README.md#radial-grid-comparison).

The Hartree potential on the exponential grid uses a [fourth-order Poisson discretization](tests/README.md#hartree-potential-on-the-exponential-grid). A three-point formula accounts for the change in radial spacing and includes the density at the outer boundary. The multigrid solver still uses the same number of grid points.

### Self-consistency

On both grids, LDA and LSDA require the total energy to change by less than `1e-11` times its magnitude. The kinetic, Hartree, electron–nucleus and exchange–correlation energies must also each change by less than `1e-7` hartree (0.1 microhartree) between iterations. This catches opposing changes that cancel in the total. These tests use unrounded energies. [Grid refinement and SCF convergence](tests/README.md#scf-convergence) address different sources of error.

### SOME DESCRIPTION

On the exponential grid, the solver integrates from the nucleus and from the outer boundary for each trial energy. It counts radial nodes to select the orbital and matches the two branches near the outermost peak. The transformed function `y(i) = exp(−iδ/2) u(r_i)` is sampled at unit steps in the grid index. Once the values agree, matching the centered slopes of `y` is equivalent to matching the radial derivatives of `u`. The uniform-grid solver still selects the energy by shooting inward to the origin.

The [solver tests](tests/README.md#comparing-the-shooting-methods) include a comparison with exact hydrogen eigenvalues and radial wavefunctions. The example runs below predate derivative matching.

As it's LDA (originally that was the case, now it has LSDA as well) and there is the assumption of spherical symmetry (for non occupied shells you don't really have it except for the 'special' cases when you go with LSDA, for the others there is cylindrical symmetry), it kind of works only for noble gases, but you can get quite ok results for other atoms, too.

Here is what I get in a bad scenario, Radon:

```
Step: 53
Energy 1s: -3204.756288 Num nodes: 0
Energy 2s: -546.577961 Num nodes: 1
Energy 2p: -527.533025 Num nodes: 0
Energy 3s: -133.369145 Num nodes: 2
Energy 3p: -124.172863 Num nodes: 1
Energy 3d: -106.945007 Num nodes: 0
Energy 4s: -31.230804 Num nodes: 3
Energy 4p: -27.108985 Num nodes: 2
Energy 4d: -19.449995 Num nodes: 1
Energy 4f: -8.953318 Num nodes: 0
Energy 5s: -5.889683 Num nodes: 4
Energy 5p: -4.408703 Num nodes: 3
Energy 5d: -1.911330 Num nodes: 2
Energy 6s: -0.626571 Num nodes: 5
Energy 6p: -0.293180 Num nodes: 4
Etotal = -21861.346900 Ekin = 21854.672704 Ecoul = 8632.016044 Eenuc = -51966.120394 Exc = -381.915254

Finished!

1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 4d10 4f14 5s2 5p6 5d10 6s2 6p6 
```

I used LSD, 17 for 'multigrid levels' (that means 131073 nodes) 0.0001 for delta, mixing 0.5 and the max radius 50.
The results are not perfect, I guess with some other parameters they might be improved somewhat. The energy levels usually get all decimals given by NIST right, but occasionally the last one is wrong.
The problem is for total energies, the total energy gets three decimals right, the partial ones get four or five decimals right. 
Here are the NIST values for comparison: https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-70
Using LSDA I've got basically the same results. The last digit from total energies was ocassionaly different, but the total energy was the same. Exc was the same.

For a lighter noble gas I get better results, for Argon for example:

```
Step: 32
Energy 1s: -113.800134 Num nodes: 0
Energy 2s: -10.794172 Num nodes: 1
Energy 2p: -8.443439 Num nodes: 0
Energy 3s: -0.883384 Num nodes: 2
Energy 3p: -0.382330 Num nodes: 1
Etotal = -525.946200 Ekin = 524.969813 Ecoul = 231.458124 Eenuc = -1253.131983 Exc = -29.242154

Finished!

1s2 2s2 2p6 3s2 3p6 
```

I used 14 for 'multigrid levels' (that means 16385 nodes), 0.0005 for delta, mixing 0.5 and the max radius 25.
The energy levels results match all given decimals from NIST. The total energy gets three decimals right, the kinetic, coulomb energy six, nuclear energy five, the exchange correlation one seems to be the worse, with only four decimals (maybe there is room for improvement there?).

Here is the NIST data for comparison: https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-7-16

There are slight differences in totals compared with the previous values I put here, possibly because I changed the integration to Romberg.

The program is faster than I expected, especially because I went to multi-grid instead of Numerov (or Runge-Kutta) for Poisson, so I expected it to be slower than with the other approach.

