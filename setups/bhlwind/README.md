# Axisymmetric BHL flow with a central wind

From the repository root, build and run the CPU example.

```sh
make SETUP=bhlwind PARALLEL=1 GPU=0 MPICUDA=0
mpiexec -n 2 ./fargo3d setups/bhlwind/bhlwind.par
```

Use `PARALLEL=0` and launch `./fargo3d` directly for a serial build.
On macOS with Conda MPICH, use `MPICH_CC=/usr/bin/clang` if the wrapper
compiler is missing and `FI_PROVIDER=tcp` if MPI shutdown stalls.

The setup uses code units and a nonrotating frame around a point mass
with gravitational parameter `GM`. The axisymmetric mesh spans radius
`Ymin` to `Ymax` and colatitude 0 to π. It has no azimuthal coordinate,
so the run stops unless `Frame` is `fixed` and `OmegaFrame` is 0. The
example sets `Spacing log` for constant Δln r on one mesh and ends at
t = 0.04. Use the active face arrays in `domain_y.dat` and `domain_z.dat`
to compute cell volumes. These files include three ghost cells at each
end in a standard build.

The example is a quick smoke test, not a converged accretion flow. Its
accretion radius $2GM/v_\infty^2$ with $v_\infty$ = `AmbientSpeed` is 8,
just inside `Ymax` = 9, and t = 0.04 is a small fraction of the crossing
time `Ymax/AmbientSpeed` = 18. For a science run, put `Ymax` well beyond
the accretion radius and run for several crossing times.

`bhlwind_accretion.par` is a longer log-r run with the same physics. It
uses `Ymax` = 40 (5 accretion radii), a 128 × 112 mesh with roughly square
cells, and ends at t = 40, half the crossing time. It takes about 12 s on
two CPU ranks and writes to `outputs/bhlwind_accretion`.

```sh
mpiexec -n 2 ./fargo3d setups/bhlwind/bhlwind_accretion.par
```

The stream meets the wind head-on along the upstream axis θ = 0. Within
8.5 cells of a pole, the polar velocity update uses geometric weights.
These keep the flow next to the axis regular; plain volume weights there
pile shocked stream gas onto the axis and dent the wind front. Keep cells
near the axis roughly square, with dr ≈ r dθ. On cells twice as long
radially as they are wide, a needle of wind one or two cells across can
still grow along the axis. `utils/python/logmesh.py` gives `Ny` and `Nz`
for square cells on a log-r mesh. Even so, treat features only a cell or
two wide on the axis as suspect.

A uniform ambient stream travels along −z. The outer boundary supplies
this stream upstream and permits only outward radial flow downstream.
The inner boundary injects an isotropic wind at `Ymin` with density
`WindDensity` and radial speed `WindSpeed` on the boundary face, so gas
cannot accrete through that face. The adiabatic wind sound speed is
`WindSpeed/WindMach`. The wind and ambient pressure both follow
$P = \rho c_s^2/\Gamma$, where the ambient density, speed, and sound speed
are set by `AmbientDensity`, `AmbientSpeed`, and `AmbientSoundSpeed`.
Write real parameters with decimal points so the build recognizes them.

## Wind tracer and restart

The passive tracer stores wind mass density ρC and is advected with
the gas mass flux. The wind has C = 1 and the ambient stream C = 0.
At output n, divide `gastracer<n>.dat` by `gasdens<n>.dat` cell by cell
to recover C. The default binary fields are double precision with
shape `(Nz, Ny)` when read in NumPy. Before wind reaches the outer
boundary, the volume-integrated tracer mass is
$4\pi r_\mathrm{in}^2\rho_\mathrm{w}v_\mathrm{w}t$.

Use `./fargo3d -S 1 setups/bhlwind/bhlwind.par` to restart from merged
output 1. Keep the same mesh, `DT`, and `Ninterm`, and include the tracer
file alongside the gas fields. Prefix the command with `mpiexec -n 2`
for the MPI build.

Run `python3 test_suite/bhlwind_tracer.py` after an MPI build to check the
radial grid, injected wind mass, gravity, pressure work, and restart.
