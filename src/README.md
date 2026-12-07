# Source code

## main.c
Entry point. It parses the command-line arguments, calls the UxHw or the Monte Carlo kernel, and prints the results.

## kernel.c/h
These contain the kernel dispatch. `calculateOutputUxHw()` evaluates the selected output once with distribution arithmetic. `calculateOutputMonteCarlo()` evaluates it once per Monte Carlo iteration. Both generate the synthetic configuration from the seed and share the coalition Beta posterior.

## shapley-coalition-value-uxhw.c/h
These contain the UxHw coalition value and Shapley value. Each criterion value is a distributional Beta posterior from `UxHwDoubleBetaDist`.

## shapley-coalition-value-monte-carlo.c/h
These contain the Monte Carlo coalition value and Shapley value. Each iteration draws one sample from each Beta posterior.

## utilities.c/h
These contain the parsing and the usage text for the demo-specific command-line arguments (`-m`, `-n`, `-s`), and the printers that keep the distribution-enabled outputs distributional in the standard, JSON (`-j`), and CSV (`-o`) output.
They call the matching methods from `common.c` for the command-line arguments common to all of our C/C++ demo applications.

## common.c/h
These contain utility methods for parsing, setting, and reporting
the usage of command-line arguments common to all of our C/C++ demo applications,
as well as other methods that we commonly use across our
C/C++ demo applications, e.g., standard methods for I/O handling. These
source files are symlinks to the original files contained in the repository
[Signaloid-Demo-CommonUtilityRoutines](https://github.com/signaloid/Signaloid-Demo-CommonUtilityRoutines)
which is included as a submodule in `submodules/common`.

## uxhw.c/h
These contain methods that implement the probabilistic versions of the methods
in the UxHw API (e.g., `UxHwDoubleGaussDist`) and use the GNU Scientific Library (GSL)
random number generators to achieve that. This allows building our C/C++ demo applications
natively (i.e., on conventional architectures) and running native Monte Carlo evaluations
of our C/C++ demo applications without modifying the source code.
These source files are symlinks to the original files and are contained in the repository
[Signaloid-Demo-UxHwCompatibilityForNativeExecution](https://github.com/signaloid/Signaloid-Demo-UxHwCompatibilityForNativeExecution)
which is included as a submodule in `submodules/compat`.

## config.mk
Signaloid cores use this file to identify the source codes they will use when
building the C/C++ demo application. The top-level `Makefile` also reads it for the native build.

# To Build Natively on Non-Signaloid Platforms

Install GSL first (`apt-get install libgsl-dev` on Linux, `brew install gsl` or `port install gsl` on macOS). Then run this in the repository root.
```
make local-build
```
This builds `demo-native-mc` in the repository root.
