/*
 *	Copyright (c) 2023-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#pragma once

#include <stdlib.h>
#include <stdint.h>
#include "uncertain-modifier.h"

/**
 *	@brief	OutputDistributionIndex — selects which benchmark output to trace.
 *		Used with the -S / --select-output command-line flag.
 *
 *		On SCCE, only the selected output is traced through distributional
 *		arithmetic.  Other outputs are computed but not traced.
 */
typedef enum
{
	kOutputDistributionIndexGrandCoalition  = 0,    /* v(N): utility for the grand coalition           */
	kOutputDistributionIndexMediumCoalition = 1,    /* v(S_med): utility for a medium-sized coalition   */
	kOutputDistributionIndexEmptyCoalition  = 2,    /* v({}): utility with no sources (prior only)      */
	kOutputDistributionIndexMarginalContrib = 3,    /* v(N) - v(N\{0}): marginal contribution source 0  */
	kOutputDistributionIndexShapleySource0  = 4,    /* Shapley value of source 0 (distributional)       */
	kOutputDistributionIndexMax             = 5,
} OutputDistributionIndex;

enum
{
	kMaxSources     = 20,
	kMaxCriteria    = 8,
};

/**
 *	@brief	Benchmark parameters consumed by the kernels. The caller populates
 *		it from the command-line arguments, so the kernels do not depend on
 *		the demo's `CommandLineArguments`.
 */
typedef struct
{
	size_t      numSources;     /* M: number of information sources     */
	size_t      numCriteria;    /* N: number of decision criteria        */
	uint64_t    seed;           /* PRNG seed, nonzero                   */
} KernelParameters;

/**
 *	@brief	Synthetic benchmark configuration, generated from the seed. It holds
 *		the per-source, per-criterion Beta evidence and the derived scalar
 *		weights that the UxHw and Monte Carlo coalition values share.
 */
typedef struct
{
	size_t  numSources;
	size_t  numCriteria;
	double  weights[kMaxCriteria];
	uint8_t directions[kMaxCriteria];
	double  alphas[kMaxSources][kMaxCriteria];
	double  betas[kMaxSources][kMaxCriteria];

	/*
	 *	Normalised criterion weights, negated for minimise criteria so that
	 *	lower raw values give higher utility.
	 */
	double signedWeights[kMaxCriteria];

	/*
	 *	Shapley weight |S|! (M - |S| - 1)! / M! of a subset S that excludes
	 *	the player, indexed by |S|.
	 */
	double shapleyWeights[kMaxSources];
} BenchmarkConfig;

/**
 *	@brief	Count the sources in a coalition bitmask.
 *
 *	@param	coalition	: Bitmask: bit j set -> source j in coalition.
 *	@return			: Number of set bits.
 */
uint8_t
coalitionSize(uint32_t coalition);

/**
 *	@brief	Compute the Beta posterior of a coalition for one criterion. Starts
 *		from the uninformative prior Beta(1, 1) and adds the evidence
 *		(alpha - 1, beta - 1) of each source in the coalition. Clamps both
 *		shape parameters to at least 0.01.
 *
 *	@param	config		: Benchmark configuration.
 *	@param	coalition	: Bitmask: bit j set -> source j in coalition.
 *	@param	criterion	: Criterion index.
 *	@param	alpha		: Receives the posterior alpha.
 *	@param	beta		: Receives the posterior beta.
 */
void
calculateCoalitionBetaPosterior(
	const BenchmarkConfig * config,
	uint32_t                coalition,
	size_t                  criterion,
	double *                alpha,
	double *                beta);

/**
 *	@brief	UxHw mode kernel. Evaluates the selected output(s) once, using
 *		distributional arithmetic.
 *
 *	@param	parameters		: Benchmark parameters.
 *	@param	outputSelect		: Output to compute, or `kOutputDistributionIndexMax` for all outputs.
 *	@param	outputVariables		: Array of size `kOutputDistributionIndexMax`. Receives the selected output(s).
 */
void
calculateOutputUxHw(const KernelParameters * parameters, size_t outputSelect, uncertain double *  outputVariables);

/**
 *	@brief	Monte Carlo mode kernel. Evaluates the selected output once per
 *		Monte Carlo iteration.
 *
 *	@param	parameters			: Benchmark parameters.
 *	@param	outputSelect			: Output to compute. Must be a single output.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo iterations to run.
 *	@param	outputVariables			: Array of size `kOutputDistributionIndexMax`. Receives the selected output of the last iteration.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` entries. Receives the selected output of each iteration.
 */
void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples);
