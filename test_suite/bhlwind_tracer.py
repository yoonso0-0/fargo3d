"""Run from the repo root after building double-precision MPI bhlwind."""

from pathlib import Path
import subprocess
import tempfile

import numpy as np


PARAMETERS = Path("setups/bhlwind/bhlwind.par")
FIELDS = ("dens", "energy", "tracer", "vy", "vz")


def run(par, ranks, restart=None):
    command = ["mpiexec", "-n", str(ranks), "./fargo3d"]
    if restart is not None:
        command.extend(["-S", str(restart)])
    subprocess.run([*command, par], check=True, timeout=120)


def write_case(directory, **overrides):
    par = directory / "test.par"
    overrides["OutputDir"] = directory
    lines = PARAMETERS.read_text().splitlines()
    with par.open("w") as out:
        for line in lines:
            key = line.split()[0] if line.strip() else ""
            print(f"{key} {overrides[key]}" if key in overrides else line, file=out)
    return par


def read(directory, field, snapshot):
    return np.fromfile(directory / f"gas{field}{snapshot}.dat").reshape(64, 128)


def check_wind(directory):
    # A stronger wind run to t = 1 carries tracer past r = 3, where two
    # ranks split the log mesh, to exercise its MPI ghost exchange.
    par = write_case(directory, WindDensity=4.0, WindSpeed=4.0,
                     Ntot=20, Ninterm=10, DT=0.05)
    run(par, ranks=2)
    r = np.loadtxt(directory / "domain_y.dat")[3:-3]
    theta = np.loadtxt(directory / "domain_z.dat")[3:-3]
    np.testing.assert_allclose(r, np.geomspace(1, 9, 129), rtol=1e-14)
    volume = np.outer(-2*np.pi*np.diff(np.cos(theta)), np.diff(r**3)/3)
    for snapshot in range(3):
        density = read(directory, "dens", snapshot)
        tracer = read(directory, "tracer", snapshot)
        assert np.all(np.isfinite(density) & (density > 0))
        fraction = tracer / density
        assert np.all((fraction >= -1e-12) & (fraction <= 1 + 1e-12))
        np.testing.assert_array_equal(read(directory, "vy", snapshot)[:, 0], 4.0)
        np.testing.assert_allclose(fraction[:, -1], 0.0, atol=1e-12)
        expected_mass = 4*np.pi*4*4*snapshot*0.5
        np.testing.assert_allclose(np.sum(tracer * volume), expected_mass, rtol=1e-12)

    uninterrupted = {field: read(directory, field, 2) for field in FIELDS}
    run(par, ranks=2, restart=1)
    for field, expected in uninterrupted.items():
        np.testing.assert_allclose(read(directory, field, 2), expected, rtol=1e-12, atol=1e-14)
    assert "simulation time 1 " in (directory / "summary2.dat").read_text()


def check_pressure_work(directory):
    # Matched initial pressures. Artificial viscosity accelerates the
    # second face while the inner face keeps the prescribed wind speed.
    dt, dr = 0.0001, 1/16
    par = write_case(directory, GM=0.0, AmbientSpeed=0.0, WindSpeed=1.0,
                     WindMach=10.0, DT=dt, Ntot=1, Ninterm=1, Spacing="default")
    run(par, ranks=1)
    # Several cells from either radial boundary, gravity-free gas stays at rest.
    np.testing.assert_allclose(read(directory, "vy", 1)[:, 8:-8], 0.0, atol=1e-14)
    q = 1.41**2
    velocity = dt * q / dr
    area = (1 + dr)**2
    volume = ((1 + dr)**3 - 1) / 3
    term = dt / 3 * (velocity * area - 1) / volume
    energy = (0.009 + dt * q / dr) * (1 - term) / (1 + term)
    expected = energy + dt * (0.009 - energy * velocity * area) / volume
    np.testing.assert_allclose(read(directory, "energy", 1)[:, 0], expected, rtol=5e-10)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        work = Path(tmp).resolve().relative_to(Path.cwd())
        wind = work / "wind"
        pressure = work / "pressure"
        wind.mkdir()
        pressure.mkdir()
        check_wind(wind)
        check_pressure_work(pressure)
    print("BHL wind grid, tracer, pressure work, and restart checks passed.")
