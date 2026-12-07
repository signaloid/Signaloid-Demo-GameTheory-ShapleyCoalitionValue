[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-GameTheory-ShapleyCoalitionValue#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-GameTheory-ShapleyCoalitionValue#gh-light-mode-only)


# Shapley Coalition Value Benchmark

This application computes **Shapley coalition values** for a cooperative game-theoretic data fusion model. Given $M$ information sources, each characterized by $N$ quality criteria modelled as Beta distributions, the application computes the value $v(S)$ of a coalition $S$ as a weighted linear utility of the criteria, and attributes each source's marginal contribution using exact Shapley value computation.

The application runs on the [Signaloid Cloud Compute Engine](https://signaloid.io) (SCCE) in single-pass distributional mode, and natively as a Monte Carlo simulation that uses the UxHw® compatibility layer with GSL.

## Technical background

### Coalition value function
For a coalition $S \subseteq \{0, \ldots, M-1\}$, the value function is:

$$v(S) = \sum_{j=0}^{N-1} w_j \cdot q_j(S)$$

where $w_j$ are the criterion weights, normalized so that $\sum_j |w_j| = 1$ and negated for criteria that are minimized rather than maximized, and $q_j(S)$ is the combined quality of coalition $S$ on criterion $j$. Each source $i$'s quality on criterion $j$ follows a Beta distribution $\text{Beta}(\alpha_{ij}, \beta_{ij})$. The coalition quality $q_j(S)$ is the Beta posterior that accumulates the evidence of its sources, starting from a $\text{Beta}(1, 1)$ prior: $q_j(S) \sim \text{Beta}\left(1 + \sum_{i \in S} (\alpha_{ij} - 1), 1 + \sum_{i \in S} (\beta_{ij} - 1)\right)$. Each evaluation of $v(S)$ draws its criterion values independently, so the coalition values in the marginal contribution $v(N) - v(N \setminus \{0\})$ and in the sum that defines $\phi_0$ are independent of each other. The medium coalition $S_{\text{med}}$ is the first $\lfloor M/2 \rfloor$ sources.

### Shapley value
The Shapley value of source $i$ is the average marginal contribution across all permutations:

$$\phi_i = \frac{1}{M!} \sum_{\pi} \left[ v(S_\pi^i \cup \{i\}) - v(S_\pi^i) \right]$$

where $S_\pi^i$ is the set of sources preceding $i$ in permutation $\pi$. The demo computes the Shapley value of source 0 by exact enumeration over the $2^{M-1}$ coalitions that do not contain source 0.

## Getting started

### Cloning the Repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-GameTheory-ShapleyCoalitionValue.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on the Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application. On the platform the application performs a single distributional pass, so you do not need to set `-M` greater than 1. By default it computes all five outputs (`-S 5`) as distributions in one execution.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation using the [GNU Scientific Library](https://www.gnu.org/software/gsl/) (GSL) to sample the Beta distributions of the coalition criteria.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On macOS, install the Xcode Command Line Tools (which provide `make` and the C
compiler) and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

The top-level `Makefile` detects the GSL install location automatically, covering
MacPorts (`/opt/local`), Homebrew on Apple Silicon (`/opt/homebrew`) and Homebrew
on Intel (`/usr/local`), so no further configuration is needed on macOS.

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw® compatibility shim in `submodules/compat`.

### Execution

Run with Monte Carlo mode (required for local execution). Monte Carlo mode needs a single output, selected with `-S`:
```bash
./demo-native-mc -S 4 -M 10000 -T
```

This runs 10,000 Monte Carlo iterations to calculate the Shapley value of source 0 and prints the kernel timing. The results are stored in `data.out`, where the first line contains the execution time in microseconds (μs) and the following lines contain the output samples.

View the results:
```bash
cat data.out
```

To change the size of the game or the synthetic Beta parameters, set the number of sources, the number of criteria and the seed:
```bash
./demo-native-mc -S 0 -M 10000 -m 5 -n 3 -s 42
```

Without `-M`, the native build runs the kernel once and prints a single sample of each selected output, not a distribution.

## Command-line options

### Common options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-o` | `--output` | string | - | Path to output CSV file (not with `-M`) |
| `-S` | `--select-output` | int | 5 | Select an output (0-5): 0=grand coalition, 1=medium coalition, 2=empty coalition, 3=marginal contribution of source 0, 4=Shapley value of source 0, 5=all outputs |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo iterations (local execution only, needs a single output) |
| `-T` | `--time` | flag | false | Enable timing mode |
| `-j` | `--json` | flag | false | Output results in JSON format |
| `-h` | `--help` | flag | false | Display help message |

### Demo parameters

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-m` | `--num-sources` | int | 8 | Number of information sources (1-20) |
| `-n` | `--num-criteria` | int | 5 | Number of decision criteria (1-8) |
| `-s` | `--seed` | uint64 | `0xBAADF00DCAFEBABE` | PRNG seed for the synthetic Beta parameters (nonzero) |

## Overview of source files

| File | Description |
|------|-------------|
| `src/main.c` | Entry point. Handles command-line parsing, dispatch to the UxHw or Monte Carlo kernel, timing, and output formatting. |
| `src/kernel.c` | Kernel dispatch. Generates the synthetic configuration from the seed and implements `calculateOutputUxHw()` and `calculateOutputMonteCarlo()`. Also holds the coalition Beta posterior that both kernels share. |
| `src/kernel.h` | Declares the output enum, `KernelParameters`, the benchmark configuration, and the two kernels. |
| `src/shapley-coalition-value-uxhw.c/h` | UxHw coalition value and Shapley value. Each criterion is a distributional Beta posterior from `UxHwDoubleBetaDist`. |
| `src/shapley-coalition-value-monte-carlo.c/h` | Monte Carlo coalition value and Shapley value. Each iteration draws one sample from each Beta posterior. |
| `src/utilities.c` | Demo-specific argument parsing (`-m`, `-n`, `-s` flags). |
| `src/utilities.h` | Defines the `CommandLineArguments` struct. |
| `src/common.c/h` | Shared Signaloid demo infrastructure (CSV I/O, argument parsing, JSON output). Symlink to `submodules/common/`. |
| `src/uxhw.c/h` | UxHw API compatibility layer using GSL for native execution. Symlink to `submodules/compat/`. On SCCE, the native UxHw API is used instead. |

## References

1. L. S. Shapley, "A Value for n-Person Games." In _Contributions to the Theory of Games II_, Annals of Mathematics Studies 28, pp. 307--317, 1953.
2. [Signaloid Developer Documentation](https://docs.signaloid.io)
3. [UxHw API Reference](https://docs.signaloid.io/docs/uxhw-api/)
