# hybridmc

Hybrid Monte Carlo (HMC) codes in C99, written for an MPhys project at the
University of Edinburgh (supervisors: Brian Pendleton and Roger Horsley). 

Models:

| Name         | System                                              |
|--------------|-----------------------------------------------------|
| `plain_spin` | 2D O(3) spin model, HMC on SO(3)                    |
| `plain_qm`   | 1D quantum harmonic oscillator, standard HMC        |
| `fa_qm`      | 1D quantum harmonic oscillator, Fourier-accelerated HMC |

## Building

```sh
make            # optimised build, produces ./hmc
make debug      # with AddressSanitizer
make clean
```

The Makefile uses `gcc-16` by default; to use another compiler run
`make CC=gcc` (or `CC=clang`).

## Usage

```sh
./hmc input-file
```

The input file is a list of commands, one per line, run from top to bottom.
`#` starts a comment. Example:

```
# spin.hmc: O(3) model at beta = 0.3 on an 8x8 lattice
model       plain_spin
param       beta    0.3
param       nside   8
param       h       0.1
param       nsteps  10

seed        12345
output      data/spin_b0.3

observe     energy

thermalise  1000
run         10000
```

### Commands

| Command                    | Meaning |
|----------------------------|---------|
| `model NAME`               | Choose the model (must come first). |
| `param NAME VALUE`         | Set a model parameter. Unset parameters keep their defaults. Not allowed after the first `run`. |
| `seed N`                   | Seed the random number generator. |
| `output PREFIX`            | Write data to `PREFIX.dat` (and `PREFIX_obs.dat` for vector observables). Without it, nothing is written. |
| `observe NAME [every K]`   | Measure an observable, every K trajectories (default 1). Without any `observe` lines, every observable is measured every trajectory. |
| `thermalise N`             | Discard the first N trajectories of the next `run`. |
| `run N`                    | Run N measured trajectories, print a summary and write the output. |

### Parameters

| Model                  | Parameters |
|------------------------|------------|
| `plain_spin`           | `beta`, `nside` (lattice side), `h` (step size), `nsteps` (steps per trajectory) |
| `plain_qm`, `fa_qm`    | `omega2`, `nsites`, `h`, `nsteps`, and for the histogram `nbins`, `xmin`, `xmax` |

### Observables

| Model        | Observables |
|--------------|-------------|
| `plain_spin` | `energy` (energy per bond) |
| `plain_qm`   | `xbar`, `x2bar`, `xhist` (histogram of x, vector) |
| `fa_qm`      | `xbar`, `x2bar` |

### Output

After each `run` the program prints the acceptance rate, <e^{-dH}> (which
should be 1 within errors) and, for each scalar observable, its mean, error
and integrated autocorrelation time.

`PREFIX.dat` has one row per measurement: trajectory number, dH, then one
column per scalar observable. Each vector observable goes in its own file,
`PREFIX_NAME.dat`, with one row per measurement.

## Layout

```
main.c          entry point
src/config.c    input-file parser
src/hmc.c       model-independent HMC driver
src/spin.c      O(3) spin model
src/qm.c        harmonic oscillator
src/fa_qm.c     Fourier-accelerated harmonic oscillator
src/obs.c       observable tables
src/stats.c     means, errors, autocorrelation times
src/io.c        data files and run summary
src/fft.c       radix-2 FFT
src/rng.c       random numbers
src/matrix.c    complex matrices
```

## Licence

GNU General Public License v3.0 or later. See [LICENSE](LICENSE).
